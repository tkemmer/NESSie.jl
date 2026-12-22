using NESSie.BEM
using NESSie.BEM: _get_laplace_matrices, _get_yukawa_matrices, LocalSystemMatrix,
    NonlocalSystemMatrix
using NESSie: yukawa
using FillArrays: Zeros

@testset "FillArrays extension" begin
    @test Base.get_extension(NESSie, :NESSieFillArraysExt) isa Module

    for T in testtypes
        model = Format.readoff(nessie_data_path("born/na.off"), T)
        Ξ = [elem.center for elem in model.elements]
        n = length(Ξ)

        iV, iK = _get_laplace_matrices(Ξ, model.elements)
        iVy, iKy = _get_yukawa_matrices(Ξ, model.elements, yukawa(model.params))
        As = (
            iV, iK, iVy, iKy,
            LocalSystemMatrix(iK, model.params),
            NonlocalSystemMatrix(Ξ, model.elements, model.params)
        )

        for A in As
            res = A * Zeros{T}(size(A, 2))
            @test res isa Zeros{T, 1}
            @test res == zeros(T, size(A, 1))
            @test_throws DimensionMismatch A * Zeros{T}(size(A, 2) + 1)
        end
    end
end
