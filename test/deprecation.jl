using NESSie.TestModel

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
