@testset "show" begin
    nodes = Vector{Float64}[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]

    elem = Triangle(nodes[1], nodes[2], nodes[3])
    @test repr(elem) ==
        "$(typeof(elem))(v1 = [0.0, 0.0, 0.0], v2 = [1.0, 0.0, 0.0], v3 = [0.0, 1.0, 0.0])"
    @test repr(MIME"text/plain"(), elem) == repr(elem)

    elem = Tetrahedron(nodes...)
    @test repr(elem) == "$(typeof(elem))(v1 = [0.0, 0.0, 0.0], v2 = [1.0, 0.0, 0.0], " *
        "v3 = [0.0, 1.0, 0.0], v4 = [0.0, 0.0, 1.0])"
    @test repr(MIME"text/plain"(), elem) == repr(elem)

    charge = Charge(1.0, 2.0, 3.0, 0.5)
    @test repr(charge) == "$(typeof(charge))(pos = [1.0, 2.0, 3.0], val = 0.5)"
    @test repr(MIME"text/plain"(), charge) == repr(charge)

    model = Model(nodes, [Triangle(nodes[1], nodes[2], nodes[3])], [charge])
    @test repr(model) ==
        "$(typeof(model))(nodes = 4, elements = 1, charges = 1)"
    @test repr(MIME"text/plain"(), model) == repr(model)
end

@testset "Charge" begin
    for T in testtypes
        charge = Charge(T(1), T(2), T(3), T(0.5))
        @test charge isa Charge{T}
        @test charge.pos isa Vector{T}
        @test charge.pos == T[1, 2, 3]
        @test charge.val isa T
        @test charge.val == T(0.5)
        @test charge == Charge(T[1, 2, 3], T(0.5))
        @test charge != Charge(T[1, 2, 3], T(-0.5))
    end
end
