using NESSie: _molpotential, _molpotential_dn
using NESSie.BEM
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

@testset "obspoints_line" begin
    for T in testtypes
        u = T[0, 0, 0]
        v = T[2, 2, 2]
        @test (@test_deprecated obspoints_line(u, v, 3)) == LinRange(u, v, 3)
    end
end

@testset "obspoints_plane" begin
    for T in testtypes
        Ξ = [collect(Ξ) for Ξ in (@test_deprecated obspoints_plane(
            T[1, 0, 0], T[0, 0, -1], T[0, 1, 0], 3, 3
        ))]
        @test length(Ξ) == 3
        @test Ξ[1] == [T[0, 0, -1], T[0, 0.5, -0.5], T[0, 1, 0]]
        @test Ξ[2] == [T[0.5, 0, -0.5], T[0.5, 0.5, 0], T[0.5, 1, 0.5]]
        @test Ξ[3] == [T[1, 0, 0], T[1, 0.5, 0.5], T[1, 1, 1]]
        Ξ = [collect(Ξ) for Ξ in (@test_deprecated obspoints_plane(
            T[1, 0, 0], T[1, 1, 1], T[0, 1, 0], 3, 3
        ))]
        @test length(Ξ) == 3
        @test Ξ[1] == [T[1, 1, 1], T[0.5, 1, 0.5], T[0, 1, 0]]
        @test Ξ[2] == [T[1, 0.5, 0.5], T[0.5, 0.5, 0], T[0, 0.5, -0.5]]
        @test Ξ[3] == [T[1, 0, 0], T[0.5, 0, -0.5], T[0, 0, -1]]
    end
end

@testset "meshunion" begin
    for T in testtypes
        nodes = Vector{T}[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        model = Model(nodes, [Tetrahedron(nodes...)])
        @test (@test_deprecated meshunion(model, model)) isa Model{T, Tetrahedron{T}}
    end
end

@testset "BEM solver and potentials" begin
    for T in testtypes, lt in (LocalES, NonlocalES)
        ion = bornion("Na", T)
        model = Model(ion)
        bem = solve(lt, model)
        ξΩ = T[0, 0, ion.radius / 2]
        ξΓ = T[0, 0, ion.radius]
        ξΣ = T[0, 0, 2ion.radius]

        @test (@test_deprecated solve_implicit(lt, model)) == bem
        @test (@test_deprecated φΩ(ξΩ, bem)) == espotential(:Ω, ξΩ, bem)
        @test (@test_deprecated φΓ(ξΓ, bem)) == espotential(:Γ, ξΓ, bem)
        @test (@test_deprecated φΣ(ξΣ, bem)) == espotential(:Σ, ξΣ, bem)
    end
end

@testset "file name-based writers" begin
    for T in testtypes
        nodes = Vector{T}[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        surface = Model(
            nodes,
            Triangle{T}[Triangle(nodes[1], nodes[2], nodes[3]), Triangle(nodes[1], nodes[2], nodes[4])]
        )
        volume = Model(nodes, [Tetrahedron(nodes...)])

        mktemp() do fname, _
            @test_deprecated Format.writexml3d_json(fname, surface)
            @test strip(read(fname, String)) ==
                readback(fh -> Format.writexml3d_json(fh, surface))

            @test_deprecated Format.writexml3d_json(fname, nodes)
            @test strip(read(fname, String)) == readback(fh -> Format.writexml3d_json(fh, nodes))

            @test_deprecated Format.writexml3d_xml(fname, nodes)
            @test strip(read(fname, String)) == readback(fh -> Format.writexml3d_xml(fh, nodes))

            @test_deprecated Format.writeskel(fname, surface)
            @test strip(read(fname, String)) == readback(fh -> Format.writeskel(fh, surface))

            @test_deprecated Format.writevtk(fname, volume)
            @test strip(read(fname, String)) == readback(fh -> Format.writevtk(fh, volume))
        end
    end
end

@testset "readmcsf (file name)" begin
    for T in testtypes
        fname = nessie_data_path("test/simple.mcsf")

        model = @test_deprecated Format.readmcsf(fname, T)
        @test model isa Model{T, Tetrahedron{T}}
        @test length(model.nodes) == 4
        @test length(model.elements) == 2
        @test model == open(fh -> Format.readmcsf(fh, T), fname)

        model = @test_deprecated Format.readmcsf(fname, fname, T)
        @test model isa Model{T, Tetrahedron{T}}
        @test length(model.nodes) == 4
        @test length(model.elements) == 4
    end
end

@testset "IOStream-based writers and readers" begin
    for T in testtypes
        nodes = Vector{T}[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        surface = Model(
            nodes,
            Triangle{T}[Triangle(nodes[1], nodes[2], nodes[3]), Triangle(nodes[1], nodes[2], nodes[4])]
        )
        volume = Model(nodes, [Tetrahedron(nodes...)])

        @test_deprecated readback(fh -> Format.writexml3d_json(fh, surface))
        @test_deprecated readback(fh -> Format.writexml3d_json(fh, nodes))
        @test_deprecated readback(fh -> Format.writexml3d_xml(fh, nodes))
        @test_deprecated readback(fh -> Format.writeskel(fh, surface))
        @test_deprecated readback(fh -> Format.writevtk(fh, surface))
        @test_deprecated readback(fh -> Format.writevtk(fh, volume))

        model = open(nessie_data_path("test/simple.mcsf")) do fh
            @test_deprecated Format.readmcsf(fh, T)
        end
        @test model isa Model{T, Tetrahedron{T}}
    end
end

@testset "Radon potentials" begin
    using NESSie.Radon: _regularyukawapot

    for T in testtypes
        x = ones(T, 3)
        ξ = -ones(T, 3)
        normal = T[0, 0, 1]
        yuk = T(7)

        @test (@test_deprecated NESSie.Radon.regularyukawapot(x, ξ, yuk)) ==
            _regularyukawapot(SingleLayer, x, ξ, yuk)
        @test (@test_deprecated NESSie.Radon.regularyukawapot(x, ξ, yuk, normal)) ==
            _regularyukawapot(SingleLayer, x, ξ, yuk, normal)
        @test (@test_deprecated NESSie.Radon.∂ₙregularyukawapot(x, ξ, yuk, normal)) ==
            _regularyukawapot(DoubleLayer, x, ξ, yuk, normal)
    end
end

@testset "Rjasanow potentials" begin
    using NESSie.Rjasanow: _laplacepot

    for T in testtypes
        elem = Triangle(T[0, 0, 0], T[0, 1, 0], T[0, 0, 1])
        ξ = T[0, -1, 0]

        for ptype in (SingleLayer, DoubleLayer)
            @test (@test_deprecated NESSie.Rjasanow.laplacepot(ptype, ξ, elem, zero(T))) ==
                _laplacepot(ptype, ξ, elem, zero(T))
        end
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

@testset "Xie test model potentials" begin
    for T in testtypes
        xie = NonlocalXieModel1(XieSphere(T(2), [Charge(T[0, 0, 0, 1]...)]), 5)
        ξΩ = T[0, 0, 1]
        ξΣ = T[0, 0, 3]

        @test (@test_deprecated φΩ(ξΩ, xie)) == espotential(:Ω, ξΩ, xie)
        @test (@test_deprecated φΣ(ξΣ, xie)) == espotential(:Σ, ξΣ, xie)
    end
    @test TestModel.XieModel === XieSphere
end
