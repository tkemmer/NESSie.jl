using NESSie.BEM
using NESSie.BEM: _get_laplace_matrices, _get_yukawa_matrices, LocalSystemMatrix,
    NonlocalSystemMatrix
using NESSie: yukawa
using LinearAlgebra: I, diag, mul!

#=
    Explicit representations of the potential matrices V, K, Vʸ-V, and Kʸ-K for the given
    model (with the surface element centroids as observation points)
=#
function explicit_potential_matrices(model::Model{T}) where T
    Ξ = [elem.center for elem in model.elements]
    n = length(Ξ)
    V, K, Vy, Ky = (Matrix{T}(undef, n, n) for _ in 1:4)
    Rjasanow.laplacecoll!(SingleLayer, V, model.elements, Ξ)
    Rjasanow.laplacecoll!(DoubleLayer, K, model.elements, Ξ)
    Radon.regularyukawacoll!(SingleLayer, Vy, model.elements, Ξ, yukawa(model.params))
    Radon.regularyukawacoll!(DoubleLayer, Ky, model.elements, Ξ, yukawa(model.params))
    (V, K, Vy, Ky)
end

@testset "implicit potential matrices" begin
    for T in testtypes
        model = Format.readoff(nessie_data_path("born/na.off"), T)
        Ξ = [elem.center for elem in model.elements]
        n = length(Ξ)
        V, K, Vy, Ky = explicit_potential_matrices(model)
        x = collect(T, LinRange(-1, 1, n))
        B = hcat(x, reverse(x), ones(T, n))

        iV, iK = _get_laplace_matrices(Ξ, model.elements)
        iVy, iKy = _get_yukawa_matrices(Ξ, model.elements, yukawa(model.params))

        for (A, iA) in ((V, iV), (K, iK), (Vy, iVy), (Ky, iKy))
            @test size(iA) == size(A)
            @test iA * x ≈ A * x
            @test iA * view(B, :, 1:2:3) ≈ A * B[:, 1:2:3]
            @test mul!(zeros(T, n), iA, x) ≈ A * x
        end

        # single entries
        for (i, j) in ((1, 1), (1, n), (n, 2))
            @test Radon.regularyukawacoll(
                SingleLayer, Ξ[i], model.elements[j], yukawa(model.params)
            ) ≈ Vy[i, j]
            @test Radon.regularyukawacoll(
                DoubleLayer, Ξ[i], model.elements[j], yukawa(model.params)
            ) ≈ Ky[i, j]
        end
    end
end

@testset "LocalSystemMatrix" begin
    for T in testtypes
        model = Format.readoff(nessie_data_path("born/na.off"), T)
        Ξ = [elem.center for elem in model.elements]
        n = length(Ξ)
        _, K, _, _ = explicit_potential_matrices(model)
        x = collect(T, LinRange(-1, 1, n))

        frac = model.params.εΩ / model.params.εΣ
        Ad = T(2π) * (1 + frac) * I + (frac - 1) * K

        _, iK = _get_laplace_matrices(Ξ, model.elements)
        A = LocalSystemMatrix(iK, model.params)
        @test size(A) == (n, n)
        @test A * x ≈ Ad * x
        @test mul!(zeros(T, n), A, x) ≈ Ad * x
        @test diag(A) ≈ diag(Ad)
        @test_throws ErrorException diag(A, 1)
    end
end

@testset "NonlocalSystemMatrix" begin
    for T in testtypes
        model = Format.readoff(nessie_data_path("born/na.off"), T)
        Ξ = [elem.center for elem in model.elements]
        n = length(Ξ)
        V, K, Vy, Ky = explicit_potential_matrices(model)
        x = collect(T, LinRange(-1, 1, 3n))

        εΩ, εΣ, ε∞ = model.params.εΩ, model.params.εΣ, model.params.ε∞
        σ = T(2π) * I
        Z = zeros(T, n, n)
        Ad = [
            σ - Ky - K   (εΩ/ε∞ - εΩ/εΣ) * Vy + εΩ/ε∞ * V   ε∞/εΣ * Ky;
            σ + K        -V                                 Z;
            Z            εΩ/ε∞ * V                          σ - K
        ]

        A = NonlocalSystemMatrix(Ξ, model.elements, model.params)
        @test A isa NonlocalSystemMatrix{T}
        @test size(A) == (3n, 3n)
        @test A * x ≈ Ad * x
        @test mul!(zeros(T, 3n), A, x) ≈ Ad * x
        @test diag(A) ≈ diag(Ad)
        @test_throws ErrorException diag(A, 1)
    end
end
