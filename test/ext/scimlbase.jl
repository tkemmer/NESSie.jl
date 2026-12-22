using NESSie.BEM
using NESSie.BEM: _get_laplace_matrices, _get_yukawa_matrices, LocalSystemMatrix,
    NonlocalSystemMatrix
using NESSie: yukawa
using SciMLBase: AbstractNoTimeSolution

#=
    Minimal solution type for testing purposes; the extension only relies on the abstract
    type and the `u` field
=#
struct TestSolution{T} <: AbstractNoTimeSolution{T, 1}
    u::Vector{T}
end

@testset "SciMLBase extension" begin
    @test Base.get_extension(NESSie, :NESSieSciMLBaseExt) isa Module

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
            x   = collect(T, LinRange(-1, 1, size(A, 2)))
            sol = TestSolution(x)
            res = A * sol
            @test res isa Vector{T}
            @test res == A * x
        end
    end
end
