using NESSie: _molpotential, _molpotential_dn
using NESSie.TestModel

const mcsf_content = """
mcsf_begin=1;

    dim = 3;
    dimii = 3;
vertices = 4;
simplices = 2;
vert=[
%------------------------------------------------------------------------------
%  Node-ID  Chrt        X-Coordinate        Y-coordinate        Z-coordinate
%---------  ----     ----------------     ----------------     ----------------
        0    2      0.0000000000e+00     0.0000000000e+00     0.0000000000e+00
        1    2      1.0000000000e+00     0.0000000000e+00     0.0000000000e+00
        2    2      0.0000000000e+00     1.0000000000e+00     0.0000000000e+00
        3    2      0.0000000000e+00     0.0000000000e+00     1.0000000000e+00
];
simp=[
%------------------------------------------------------------------------------------------
%  Simp-ID Grp    Mat          Face-Types                      Vertex-Numbers
%--------- ---    ---    ---------------------  -------------------------------------------
        0  0      0      0     0     0     0           0          1          2          3
        1  0      1      0     0     0     0           3          2          1          0
];
mcsf_end=1;"""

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

@testset "file name-based writers" begin
    for T in testtypes
        nodes = Vector{T}[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        surface = Model(
            nodes,
            Triangle{T}[Triangle(nodes[1], nodes[2], nodes[3]), Triangle(nodes[1], nodes[2], nodes[4])]
        )
        volume = Model(nodes, [Tetrahedron(nodes...)])

        mktempdir() do dir
            fname = joinpath(dir, "out")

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
        mktempdir() do dir
            fname = joinpath(dir, "model.mcsf")
            write(fname, mcsf_content)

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
