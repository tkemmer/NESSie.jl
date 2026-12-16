testfiles = ((mktemp()..., mktemp()..., (0,0)), # empty file
            (mktemp()..., mktemp()..., (3,2))) # dummy file

write(testfiles[2][2], """
# MSMS solvent excluded surface vertices
#vertex #sphere density probe_r
x  x  x  x
0.0 0.0 0.0 x x x x x x
1.0 2.0 3.0 x x x x x x
-2.00001 1.337 42.0 x x x x x x
""")

write(testfiles[2][4], """
# MSMS solvent excluded surface faces
#faces  #sphere density probe_r
x  x  x  x
1 2 3 x x
2 3 1 x x
""")

@testset "readmsms" begin
    try
        for (fnamev, fv, fnamef, ff, len) in testfiles, fn in ("single", "bulk"), T in testtypes
            seekstart(fv)
            seekstart(ff)
            nodes = (); elements = ()
            if fn == "single"
                # check single methods
                nodes = Format.readmsms_nodes(fv, T)
                elements = Format.readmsms_elements(ff, nodes)
            elseif fn == "bulk"
                # check bulk method (implicit single methods with atstart=true)
                model = Format.readmsms(fv, ff, T)
                nodes, elements = (model.nodes, model.elements)
            end
            # check return types
            @test typeof(nodes) == Vector{Vector{T}}
            @test typeof(elements) == Vector{Triangle{T}}
            # check lengths
            @test length(nodes) == len[1]
            @test length(elements) == len[2]

            # check content
            if fnamev == testfiles[2][1]
                @test nodes[1] == T[0, 0, 0]
                @test nodes[2] == T[1, 2, 3]
                @test nodes[3] == T[-2.00001, 1.337, 42]
                @test elements[1].v1 === nodes[1]
                @test elements[1].v2 === nodes[2]
                @test elements[1].v3 === nodes[3]
                @test elements[2].v1 === nodes[2]
                @test elements[2].v2 === nodes[3]
                @test elements[2].v3 === nodes[1]
            end
        end
    finally
        [begin close(fv); rm(fnamev); close(ff); rm(fnamef) end for (fnamev, fv, fnamef, ff, _) in testfiles]
    end
end

@testset "readmsms (file name)" begin
    for T in testtypes
        mktempdir() do dir
            fname = joinpath(dir, "model")
            write("$fname.vert", """
            # MSMS solvent excluded surface vertices
            #vertex #sphere density probe_r
            x  x  x  x
            0.0 0.0 0.0 x x x x x x
            1.0 2.0 3.0 x x x x x x
            -2.00001 1.337 42.0 x x x x x x
            """)
            write("$fname.face", """
            # MSMS solvent excluded surface faces
            #faces  #sphere density probe_r
            x  x  x  x
            1 2 3 x x
            2 3 1 x x
            """)

            model = Format.readmsms(fname, T)
            @test model isa Model{T, Triangle{T}}
            @test model.nodes == Vector{T}[[0, 0, 0], [1, 2, 3], [-2.00001, 1.337, 42]]
            @test length(model.elements) == 2
            @test model.elements[1].v1 === model.nodes[1]
            @test model.elements[1].v2 === model.nodes[2]
            @test model.elements[1].v3 === model.nodes[3]
            @test model.elements[2].v1 === model.nodes[2]
            @test model.elements[2].v2 === model.nodes[3]
            @test model.elements[2].v3 === model.nodes[1]

            # default type
            @test Format.readmsms(fname) isa Model{Float64, Triangle{Float64}}
        end
    end
end
