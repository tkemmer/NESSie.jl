using NESSie: _molpotential, _molpotential_dn
using NESSie.TestModel

@testset "molecular potentials" begin
    for T in testtypes
        nodes = Vector{T}[[0, 0, 0], [1, 0, 0], [0, 1, 0]]
        charges = [Charge(T[0, 0, 1, 1]...), Charge(T[1, 1, 1, -0.5]...)]
        model = Model(nodes, [Triangle(nodes...)], charges)
        Ξ = Vector{T}[[0, 0, 2], [3, -1, 2]]

        @test (@test_deprecated φmol(Ξ[1], charges)) == _molpotential(Ξ[1], charges)
        @test (@test_deprecated φmol(Ξ, charges)) == _molpotential(Ξ, charges)
        @test (@test_deprecated φmol(model)) == _molpotential(model)

        @test (@test_deprecated ∂ₙφmol(model.elements, charges)) ==
            _molpotential_dn(model.elements, charges)
        @test (@test_deprecated ∂ₙφmol(model)) == _molpotential_dn(model.elements, charges)

        # ∇(q/|ξ - x|) = -q(ξ - x)/|ξ - x|³
        @test (@test_deprecated ∇φmol(Ξ[1], charges[1:1])) ≈ T[0, 0, -1]
        @test (@test_deprecated ∇φmol(Ξ, charges)) ≈ [∇φmol(ξ, charges) for ξ in Ξ]
    end
end

@testset "Born ion potentials" begin
    for T in testtypes, lt in (LocalES, NonlocalES)
        ion = bornion("Na", T)
        ξΩ = T[0, 0, ion.radius / 2]
        ξΣ = T[0, 0, 2ion.radius]
        opt = Option(T[2, 60, 1.5, 15]...)
        ion2 = deepcopy(ion)
        ion2.params = opt

        @test (@test_deprecated φΩ(lt, ξΩ, ion)) == espotential(:Ω, lt, ξΩ, ion)
        @test (@test_deprecated φΣ(lt, ξΣ, ion)) == espotential(:Σ, lt, ξΣ, ion)
        @test (@test_deprecated φΩ(lt, ξΩ, ion, opt)) == espotential(:Ω, lt, ξΩ, ion2)
        @test (@test_deprecated φΣ(lt, ξΣ, ion, opt)) == espotential(:Σ, lt, ξΣ, ion2)
        @test ion.params == defaultopt(BornIon{T})
    end
end
