using NESSie.BEM, NESSie.TestModel

@testset "Comparison to Born test model" begin
    for T in testtypes, method in [:blas, :gmres]
        ion   = bornion("Ca", T)
        model = Model(ion)
        bem   = solve(LocalES, model; method = method)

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

        res = molpotential(reshape(Ξ, 1, length(Ξ)), bem)
        @test res isa Matrix{T}
        @test res == transpose(molpotential(Ξ, ion))

        res = molpotential((ξ for ξ in Ξ), bem)
        @test res isa Vector{T}
        @test res == molpotential(Ξ, ion)

        res = rfpotential(ξΩ, bem)
        @test res isa T
        @test res ≈ rfpotential(:Ω, LocalES, ξΩ, ion) rtol=0.05
        @test res == rfpotential(:Ω, ξΩ, bem)
        @test res == only(rfpotential(:Ω, [ξΩ], bem))
        @test res == only(rfpotential(:Ω, (ξ for ξ in [ξΩ]), bem))

        res = rfpotential(ξΓ, bem)
        @test res isa T
        @test res ≈ rfpotential(:Γ, LocalES, ξΓ, ion) rtol=0.05
        @test res == rfpotential(:Γ, ξΓ, bem)
        @test res == only(rfpotential(:Γ, [ξΓ], bem))

        res = rfpotential(ξΣ, bem)
        @test res isa T
        @test res ≈ rfpotential(:Σ, LocalES, ξΣ, ion) rtol=0.05
        @test res == rfpotential(:Σ, ξΣ, bem)
        @test res == only(rfpotential(:Σ, [ξΣ], bem))
        @test res == only(rfpotential(:Σ, reshape([ξΣ], 1, 1), bem))
        @test res == only(rfpotential(:Σ, (ξ for ξ in [ξΣ]), bem))

        res = rfpotential(Ξ, bem)
        @test res isa Vector{T}
        @test res ≈ rfpotential(LocalES, Ξ, ion) rtol=0.05

        res = rfpotential(reshape(Ξ, 1, length(Ξ)), bem)
        @test res isa Matrix{T}
        @test res ≈ transpose(rfpotential(LocalES, Ξ, ion)) rtol=0.05

        res = rfpotential((ξ for ξ in Ξ), bem)
        @test res isa Vector{T}
        @test res ≈ rfpotential(LocalES, Ξ, ion) rtol=0.05

        res = espotential(ξΩ, bem)
        @test res isa T
        @test res ≈ espotential(:Ω, LocalES, ξΩ, ion) rtol=0.05
        @test res == espotential(:Ω, ξΩ, bem)
        @test res == only(espotential(:Ω, [ξΩ], bem))
        @test res == only(espotential(:Ω, (ξ for ξ in [ξΩ]), bem))

        res = espotential(ξΓ, bem)
        @test res isa T
        # φ on Γ is the small difference of two large terms (φ* ≈ -φ_mol), so even small
        # errors in φ* dominate the result; φ* itself is compared to the Born model above
        @test res ≈ rfpotential(ξΓ, bem) + molpotential(ξΓ, bem)
        @test res == espotential(:Γ, ξΓ, bem)
        @test res == only(espotential(:Γ, [ξΓ], bem))

        res = espotential(ξΣ, bem)
        @test res isa T
        @test res ≈ espotential(:Σ, LocalES, ξΣ, ion) rtol=0.05
        @test res == espotential(:Σ, ξΣ, bem)
        @test res == only(espotential(:Σ, [ξΣ], bem))
        @test res == only(espotential(:Σ, reshape([ξΣ], 1, 1), bem))
        @test res == only(espotential(:Σ, (ξ for ξ in [ξΣ]), bem))

        res = espotential(Ξ, bem)
        @test res isa Vector{T}
        @test res ≈ espotential(LocalES, Ξ, ion) rtol=0.05
        @test res ≈ rfpotential(Ξ, bem) .+ molpotential(Ξ, bem)

        res = espotential(reshape(Ξ, 1, length(Ξ)), bem)
        @test res isa Matrix{T}
        @test res ≈ transpose(espotential(LocalES, Ξ, ion)) rtol=0.05
        @test res ≈ transpose(rfpotential(Ξ, bem) .+ molpotential(Ξ, bem))

        res = espotential((ξ for ξ in Ξ), bem)
        @test res isa Vector{T}
        @test res ≈ espotential(LocalES, Ξ, ion) rtol=0.05
        @test res ≈ rfpotential(Ξ, bem) .+ molpotential(Ξ, bem)

        res = rfenergy(bem)
        @test res isa T
        @test res ≈ rfenergy(LocalES, ion) rtol=0.05

        @test_throws ErrorException rfpotential(:Foo, ξΩ, bem)
        @test_throws ErrorException rfpotential(:Foo, Ξ, bem)
        @test_throws ErrorException espotential(:Foo, ξΩ, bem)
        @test_throws ErrorException espotential(:Foo, Ξ, bem)
    end
end

@testset "Invalid solver method" begin
    for T in testtypes, lt in (LocalES, NonlocalES)
        model = Model(bornion("Ca", T))
        @test_throws ArgumentError solve(lt, model; method = :foo)
    end
end
