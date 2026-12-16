@testset "potprefactor" begin
    using NESSie: potprefactor

    for T in testtypes
        @test typeof(potprefactor(T)) == T
    end
    @test potprefactor() === potprefactor(Float64)
end

@testset "defaultopt" begin
    for T in testtypes
        @test typeof(defaultopt(T)) == Option{T}
    end
    @test defaultopt() == defaultopt(Float64)
end

@testset "_etol" begin
    using NESSie: _etol

    for T in testtypes
        @test typeof(_etol(T)) == T
        @test zero(T) < _etol(T) < one(T)
    end
end

@testset "show (Option)" begin
    opt = Option(2.0, 78.0, 1.8, 20.0)
    @test repr(opt) == "$(typeof(opt))(εΩ = 2.0, εΣ = 78.0, ε∞ = 1.8, λ = 20.0)"
    @test repr(MIME"text/plain"(), opt) == repr(opt)
end
