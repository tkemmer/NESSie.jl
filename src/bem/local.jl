# =========================================================================================
"""
    struct LocalBEMResult{T, E} <: BEMResult{T, E}
        model::Model{T, E}
        u    ::Vector{T}   # [γ₀int(φ*)](ξ)    ∀ ξ ∈ Ξ; premultiplied by 4π⋅ε0
        q    ::Vector{T}   # [γ₁int(φ*)](ξ)    ∀ ξ ∈ Ξ; premultiplied by 4π⋅ε0
        umol ::Vector{T}   # [γ₀int(φ*mol)](ξ) ∀ ξ ∈ Ξ; premultiplied by 4π⋅ε0
        qmol ::Vector{T}   # [γ₁int(φ*mol)](ξ) ∀ ξ ∈ Ξ; premultiplied by 4π⋅ε0
    end

Result data of the local solving process to be used for potential computation and
post-processing, with `Ξ` being the list of observation points, that is, the set of
triangle centroids.
"""
@auto_hash_equals struct LocalBEMResult{T, E} <: BEMResult{T, E}
    """Surface model"""
    model::Model{T, E}
    """[γ₀int(φ*)](ξ) for all observation points ξ"""
    u::Vector{T}
    """[γ₁int(φ*)](ξ) for all observation points ξ"""
    q::Vector{T}
    """[γ₀int(φ*mol)](ξ) for all observation points ξ"""
    umol::Vector{T}
    """[γ₁int(φ*mol)](ξ) for all observation points ξ"""
    qmol::Vector{T}
end


# =========================================================================================
"""
    solve(::Type{<: LocalityType}, ::Model{T, Triangle{T}})

Computes the full local or nonlocal cauchy data on the surface of the given biomolecule.

# Return type
[`LocalBEMResult{T, Triangle{T}}`](@ref) or [`NonlocalBEMResult{T, Triangle{T}}`](@ref)

# Supported keyword arguments
 - `method::Symbol = :gmres`
   Solver implementation to be used (supported arguments: `:gmres` and `:blas`)
 - `method=:gmres` *only*: all keyword arguments of [`IterativeSolvers.gmres`]\
   (https://iterativesolvers.julialinearalgebra.org/stable/linear_systems/gmres/), except
   for `log`, using the following default values:
    * `verbose::Bool = true`
    * `restart::Int = 200`
    * `Pl = Preconditioners.DiagonalPreconditioner(A)`

!!! note "Solver implementations"
    The `:blas` method uses an explicit representation for the BEM systems and requires a
    substantial amount of memory that might easily exceed the available resources on your machine
    (the memory demands scale quadratically with the number of surface elements). The `:gmres`
    method, on the other hand, uses implicit system representations, which provide a small memory
    footprint even for large systems (the memory demands scale only linearly with the number of
    surface elements). This comes at the cost of additional computation time, which might exceed
    several hours, depending on the system size. If possible, we recommend the use of our CUDA-
    accelerated solvers from the [`CuNESSie.jl`](https://github.com/tkemmer/CuNESSie.jl) package
    instead.

!!! note "Nonlocal boundary condition"
    The nonlocal BEM system follows [[Hil05]](@ref Bibliography) (Theorem 5.4.1). It closes
    the system with the approximation (5.181),
    ``\\mathbf{D}_Σ ⋅ \\hat{\\mathbf{n}} = -ε_0 ε_∞ ∂_n φ_Σ``, which neglects the nonlocal
    integral in the normal component of the dielectric displacement (5.180). Combined with
    the interface condition (5.177), this replaces ``∂_n ψ_Σ`` by ``ε_0 ε_∞ ∂_n φ_Σ``,
    that is, ``ε_Ω ∂_n (φ^* + φ_{mol}) = ε_∞ ∂_n φ_Σ`` on ``Γ``. The nonlocal solutions
    therefore converge to the solution of this approximate model rather than to the full
    nonlocal (Lorentzian) model
    (cf. [`NonlocalXieModel2`](@ref NESSie.TestModel.NonlocalXieModel2)). In particular,
    they do not converge to any of the analytical nonlocal test models in
    `NESSie.TestModel`. For a Born ion of radius ``a``, the approximate model replaces the
    factor ``\\sinh(ν)e^{-ν}/ν`` of the nonlocal Born formula (Eq. 3.57) by ``1/(1+ν)``,
    with ``ν = \\sqrt{ε_Σ/ε_∞}\\,a/λ``. For the default parameters, the resulting deviation
    in the reaction field energy is about 2 % for a Born ion and can exceed 10 % for
    multi-charge [`XieSphere`](@ref NESSie.TestModel.XieSphere) models.
 """
function solve(
    lt::Type{<: LocalityType},
    model::Model{T, Triangle{T}};
    method::Symbol = :gmres,
    kwargs...
) where T
    method === :gmres && return _solve_implicit(lt, model; kwargs...)
    method === :blas  && return _solve_explicit(lt, model; kwargs...)
    throw(ArgumentError("Invalid method '$method'! Supported values: :gmres, :blas"))
end

"""
    _solve_explicit(
             ::Type{<: LocalityType},
        model::Model{T, Triangle{T}}
    )

Computes the full local or nonlocal cauchy data on the surface of the biomolecule using an
*explicit* representation of the BEM system.

# Return type
[`LocalBEMResult{T, Triangle{T}}`](@ref) or [`NonlocalBEMResult{T, Triangle{T}}`](@ref)
"""
function _solve_explicit(
         ::Type{LocalES},
    model::Model{T, Triangle{T}}
) where T
    # observation points ξ
    Ξ = [e.center for e in model.elements]

    # compute molecular potentials for the point charges;
    # molecular potentials are initially premultiplied by 4π⋅ε0⋅εΩ
    umol = model.params.εΩ .\ _molpotential(model)
    qmol = model.params.εΩ .\ _molpotential_dn(model)

    # convenience aliases
    εΩ = model.params.εΩ
    εΣ = model.params.εΣ
    numelem = length(model.elements)

    # system matrix M
    m = zeros(T, numelem, numelem)
    k = Array{T}(undef, numelem, numelem)
    v = zeros(T, numelem, numelem)

    # right-hand sides bᵤ and b_q
    b = zeros(T, numelem)

    # Mᵤ = (1 + εΩ/εΣ) ⋅ σ;
    # since all other components of the system matrix will be premultiplied by 4π,
    # do the same for σ here
    _pluseye!(m, (1 + εΩ/εΣ) * T(4π * σ))

    #=
        generate and apply V
    =#
    # M_q = V
    Rjasanow.laplacecoll!(SingleLayer, v, model.elements, Ξ)

    # bᵤ -= εΩ/εΣ ⋅ V ⋅ qmol
    _gemv!(-εΩ/εΣ, v, qmol, b)

    #=
        generate and apply K
    =#
    Rjasanow.laplacecoll!(DoubleLayer, k, model.elements, Ξ)

    # Mᵤ += (εΩ/εΣ - 1) ⋅ K
    _axpy!(εΩ/εΣ - 1, k, m)

    # bᵤ = (K - σ) ⋅ umol
    # again, we apply a prefactor of 4π to σ to match the other components of the vector
    _pluseye!(k, -T(4π * σ))
    _gemv!(one(T), k, umol, b)

    #=
        u = b / M, with
        b = (K - σ) ⋅ umol - εΩ/εΣ ⋅ V ⋅ qmol, and
        M = (1 + εΩ/εΣ) ⋅ σ + (εΩ/εΣ - 1) ⋅ K.
    =#
    u = lu!(m) \ b

    # b_q = (σ + K) ⋅ u
    fill!(b, zero(T))
    _pluseye!(k, T(8π * σ)) # meh...
    _gemv!(one(T), k, u, b)

    #=
        q = V^{-1}⋅(σ + K)u
    =#
    q = lu!(v) \ b

    LocalBEMResult(model, u, q, umol, qmol)
end


# =========================================================================================
"""
    struct LocalSystemMatrix{T} <: AbstractArray{T, 2}
        K     ::InteractionMatrix{T}   # double-layer Laplace
        params::Option{T}              # System constants
    end

Implicit representation of the first local BEM system matrix.
"""
struct LocalSystemMatrix{T} <: AbstractArray{T, 2}
    """Potential matrix `K`"""
    K     ::InteractionMatrix{T, Vector{T}, Triangle{T}, Kfun{T}}
    """System constants"""
    params::Option{T}
end

@inline Base.size(A::LocalSystemMatrix) = size(A.K)

function LinearAlgebra.diag(
    A::LocalSystemMatrix{T},
    k::Int=0
) where T
    k != 0 && error("diag not defined for k != 0 on ", typeof(A))
    (T(2π) * (1 + A.params.εΩ / A.params.εΣ)) .* ones(T, size(A, 1))
end

@inline function LinearAlgebra.mul!(
    dst::AbstractArray{T, 1},
    A::LocalSystemMatrix{T},
    x::AbstractArray{T, 1}
) where T
    dst .= A * x
end

function Base.:*(
    A::LocalSystemMatrix{T},
    x::AbstractArray{T, 1}
) where T
    frac = A.params.εΩ / A.params.εΣ
    (T(2π) * (1 + frac)) .* x .+ ((frac - 1) .* (A.K * x))
end


# =========================================================================================
"""
    _solve_implicit(
             ::Type{<: LocalityType},
        model::Model{T, Triangle{T}}
    )

Computes the full local or nonlocal cauchy data on the surface of the biomolecule using an
*implicit* representation of the BEM system.

# Return type
[`LocalBEMResult{T, Triangle{T}}`](@ref) or [`NonlocalBEMResult{T, Triangle{T}}`](@ref)
"""
function _solve_implicit(
         ::Type{LocalES},
    model::Model{T, Triangle{T}};
    kwargs...
) where T
    # observation points ξ
    Ξ = [e.center for e in model.elements]

    # compute molecular potentials for the point charges;
    # molecular potentials are initially premultiplied by 4π⋅ε0⋅εΩ
    umol = model.params.εΩ .\ _molpotential(model, tolerance=_etol(T))
    qmol = model.params.εΩ .\ _molpotential_dn(model)

    # potential matrices
    V, K = _get_laplace_matrices(Ξ, model.elements)

    # first system
    b = K * umol .- (T(2π) .* umol) .- (model.params.εΩ/model.params.εΣ .* (V * qmol))
    A = LocalSystemMatrix(K, model.params)
    u = _solve_linear_system(A, b; kwargs...)

    # second system
    b .= T(2π) .* u .+ (K * u)
    q = _solve_linear_system(V, b; kwargs...)

    LocalBEMResult(model, u, q, umol, qmol)
end
