using NESSie.BEM, NESSie.Format, NESSie.TestModel
using LinearAlgebra: ⋅, norm
using SpecialFunctions: besselk

@testset "Comparison to Born test model" begin
    for T in testtypes, method in [:blas, :gmres]
        ion   = bornion("Ca", T)
        model = Model(ion)
        bem   = solve(NonlocalES, model; method = method)

        @test repr(bem) == "$(typeof(bem))(nodes = $(length(model.nodes)), " *
            "elements = $(length(model.elements)), charges = $(length(model.charges)))"
        @test repr(MIME"text/plain"(), bem) == repr(bem)
        Ξ     = LinRange(T[0, 0, 0], T[0, 0, 10], 100)
        ξΩ    = T[0, 0, ion.radius - 0.2]
        ξΓ    = T[0, 0, ion.radius]
        ξΣ    = T[0, 0, ion.radius + 0.2]

        res = molpotential(Ξ, bem)
        @test res isa Vector{T}
        @test res == molpotential(Ξ, ion)

        res = rfpotential(ξΩ, bem)
        @test res isa T
        @test res ≈ rfpotential(:Ω, NonlocalES, ξΩ, ion) rtol=0.05
        @test res == rfpotential(:Ω, ξΩ, bem)
        @test res == only(rfpotential(:Ω, [ξΩ], bem))
        @test res == only(rfpotential(:Ω, (ξ for ξ in [ξΩ]), bem))

        res = rfpotential(ξΓ, bem)
        @test res isa T
        @test res ≈ rfpotential(:Γ, NonlocalES, ξΓ, ion) rtol=0.05
        @test res == rfpotential(:Γ, ξΓ, bem)
        @test res == only(rfpotential(:Γ, [ξΓ], bem))

        res = rfpotential(ξΣ, bem)
        @test res isa T
        @test res ≈ rfpotential(:Σ, NonlocalES, ξΣ, ion) rtol=0.05
        @test res == rfpotential(:Σ, ξΣ, bem)
        @test res == only(rfpotential(:Σ, [ξΣ], bem))

        res = rfpotential(Ξ, bem)
        @test res isa Vector{T}
        @test res ≈ rfpotential(NonlocalES, Ξ, ion) rtol=0.05

        res = rfpotential((ξ for ξ in Ξ), bem)
        @test res isa Vector{T}
        @test res ≈ rfpotential(NonlocalES, Ξ, ion) rtol=0.05

        res = espotential(ξΩ, bem)
        @test res isa T
        @test res ≈ espotential(:Ω, NonlocalES, ξΩ, ion) rtol=0.05
        @test res == espotential(:Ω, ξΩ, bem)
        @test res == only(espotential(:Ω, [ξΩ], bem))
        @test res == only(espotential(:Ω, (ξ for ξ in [ξΩ]), bem))

        res = espotential(ξΓ, bem)
        @test res isa T
        @test res ≈ espotential(:Γ, NonlocalES, ξΓ, ion) rtol=0.05
        @test res == espotential(:Γ, ξΓ, bem)
        @test res == only(espotential(:Γ, [ξΓ], bem))

        res = espotential(ξΣ, bem)
        @test res isa T
        @test res ≈ espotential(:Σ, NonlocalES, ξΣ, ion) rtol=0.05
        @test res == espotential(:Σ, ξΣ, bem)
        @test res == only(espotential(:Σ, [ξΣ], bem))

        res = espotential(Ξ, bem)
        @test res isa Vector{T}
        @test res ≈ espotential(NonlocalES, Ξ, ion) rtol=0.05
        @test res ≈ rfpotential(Ξ, bem) .+ molpotential(Ξ, bem)

        res = espotential((ξ for ξ in Ξ), bem)
        @test res isa Vector{T}
        @test res ≈ espotential(NonlocalES, Ξ, ion) rtol=0.05
        @test res ≈ rfpotential(Ξ, bem) .+ molpotential(Ξ, bem)

        res = rfenergy(bem)
        @test res isa T
        @test res ≈ rfenergy(NonlocalES, ion) rtol=0.05

        @test_throws ErrorException rfpotential(:Foo, ξΩ, bem)
        @test_throws ErrorException rfpotential(:Foo, Ξ, bem)
        @test_throws ErrorException espotential(:Foo, ξΩ, bem)
        @test_throws ErrorException espotential(:Foo, Ξ, bem)
    end
end

# Exact reaction field potential of a Born ion under the nonlocal BEM model, that is,
# the reformulated nonlocal system of [Hil05] closed by the approximate interface condition
# (5.181) εΩ ∂ₙφΩ = ε∞ ∂ₙφΣ (cf. Theorem 5.4.1). This model differs from the nonlocal
# Born formulas of [Hil05] §3.5 (as implemented in `BornIon`) by a few percent, depending
# on λ, so it allows much tighter tolerances for the BEM solver.
function _bemmodel_rfpotential(ξ::Vector{T}, ion::BornIon{T}) where T
    p = ion.params
    a = ion.radius
    q = ion.charge.val
    r = NESSie._norm(ξ .- ion.charge.pos)
    μ = NESSie.yukawa(p)
    c = (1 / p.ε∞ - 1 / p.εΣ) / (1 + μ * a)
    r <= a && return NESSie.potprefactor(T) * q / a * (1 / p.εΣ - 1 / p.εΩ + c)
    NESSie.potprefactor(T) * q / r * (1 / p.εΣ - 1 / p.εΩ + c * exp(-μ * (r - a)))
end

#=
    Reaction field energy of an origin-centered dielectric sphere of radius R containing the
    given point charges, solving the nonlocal (Lorentzian) model with the *approximate*
    interface condition εΩ ∂ₙφΩ = ε∞ ∂ₙφΣ ([Hil05], Eq. 5.181) used by the nonlocal BEM solver.
    Per charge (at distance s from the origin) and multipole order n, the potentials read
        φΩ = q sⁿ / (εΩ r^{n+1}) + aₙ (r/R)ⁿ,
        Ψ  = bₙ (R/r)^{n+1},
        φΣ = Ψ/εΣ + dₙ kₙ(κr)/kₙ(κR),
    with κ = yukawa(opt), and aₙ, bₙ, dₙ follow from the continuity of φ and the conditions
    εΩ ∂ₙφΩ = ∂ₙΨ and εΩ ∂ₙφΩ = ε∞ ∂ₙφΣ on the sphere surface.
=#
function _approx_rfenergy(R::Float64, charges, opt; len::Int = 40)
    εΩ, εΣ, ε∞ = opt.εΩ, opt.εΣ, opt.ε∞
    κ = NESSie.yukawa(opt)
    x = κ * R
    W = 0.0
    for cj in charges
        q, s = cj.val, norm(cj.pos)
        a = map(0:len) do n
            # logarithmic derivative κ kₙ'(κR) / kₙ(κR) of the modified spherical Bessel fn
            g  = κ * (-besselk(n - 0.5, x) / besselk(n + 0.5, x) - (n + 1) / x)
            m  = q * s^n / (εΩ * R^(n + 1))
            dm = -(n + 1) * m / R
            M  = [1.0             -1/εΣ                    -1.0;
                  εΩ * n / R      (n + 1) / R               0.0;
                  εΩ * n / R      ε∞ * (n + 1) / (εΣ * R)  -ε∞ * g]
            (M \ [-m, -εΩ * dm, -εΩ * dm])[1]
        end
        for ci in charges
            ri, rj = norm(ci.pos), s
            cγ = iszero(ri) || iszero(rj) ? 1.0 : clamp(ci.pos ⋅ cj.pos / (ri * rj), -1, 1)
            P  = (1.0, cγ)
            for n in 0:len
                Pn = n < 2 ? P[n + 1] : ((2n - 1) * cγ * P[2] - (n - 1) * P[1]) / n
                n ≥ 2 && (P = (P[2], Pn))
                W += ci.val * a[n + 1] * (ri / R)^n * Pn
            end
        end
    end
    W * NESSie.potprefactor(Float64) * NESSie.ec * 6.022140857e10 / 2
end

@testset "Comparison to exact solution of the BEM model" begin
    for T in testtypes, λ in T[20, 5]
        ion0  = bornion("Ca", T)
        ion   = BornIon{T}(ion0.charge, ion0.radius, Option(T[1, 78, 1.8, λ]...))
        bem   = solve(NonlocalES, Model(ion); method = :blas)
        a     = ion.radius

        for ξ in (T[0, 0, 0], T[0, 0, a - 0.2], T[0, 0, a], T[0, 0, a + 0.2], T[0, 0, a + 1])
            @test rfpotential(ξ, bem) ≈ _bemmodel_rfpotential(ξ, ion) rtol=0.01
        end

        Wref = ion.charge.val * _bemmodel_rfpotential(ion.charge.pos, ion) *
            T(NESSie.ec * 6.022140857e10 / 2)
        @test rfenergy(bem) ≈ Wref rtol=0.01

        # consistency of the multipole series with the closed-form Born solution
        ion64 = BornIon{Float64}(Charge{Float64}(ion.charge.pos, ion.charge.val),
            Float64(a), Option(Float64[1, 78, 1.8, λ]...))
        @test _approx_rfenergy(Float64(a), [ion64.charge], ion64.params) ≈ Wref rtol=1e-5
    end
end

@testset "Convergence to the BEM model for multiple off-center charges" begin
    # Xie spheres with off-center charges, where all multipole orders contribute
    for R in (1.0, 15.0)
        xie    = XieSphere(R, readpqr(nessie_data_path("xie/2LZX.pqr")), Option(2.0, 80.0, 2.0, 20.0))
        approx = _approx_rfenergy(R, xie.charges, xie.params)
        @test approx ≈ _approx_rfenergy(R, xie.charges, xie.params; len = 80)
        errs = map((0.12, 0.08)) do f
            model = Model(xie; lc_min = f * R, lc_max = (f + 0.01) * R)
            abs(rfenergy(solve(NonlocalES, model; method = :blas)) / approx - 1)
        end
        @test errs[1] < 6e-3
        @test errs[2] < 3e-3
        @test errs[2] < errs[1]
    end
end
