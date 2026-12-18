@testset "readmcsf" begin
    testfiles = (("test/empty", (0, 0)), ("test/simple.mcsf", (4, 2)))
    for (fname, len) in testfiles, fn in ("single", "bulk"), T in testtypes
        open(nessie_data_path(fname)) do fh
            nodes = (); elements = ()
            if fn == "single"
                # check single methods
                nodes = Format.readmcsf_nodes(fh, T)
                elements = Format.readmcsf_elements(fh, nodes)
            elseif fn == "bulk"
                # check bulk method
                model = Format.readmcsf(fh, T)
                nodes, elements = (model.nodes, model.elements)
            end
            # check return types
            @test typeof(nodes) == Vector{Vector{T}}
            @test typeof(elements) == Vector{Tetrahedron{T}}
            # check lengths
            @test length(nodes) == len[1]
            @test length(elements) == len[2]

            # check content
            if fname == "test/simple.mcsf"
                @test nodes[1] == T[0, 0, 0]
                @test nodes[2] == T[1, 0, 0]
                @test nodes[3] == T[0, 1, 0]
                @test nodes[4] == T[0, 0, 1]
                @test elements[1].v1 === nodes[1]
                @test elements[1].v2 === nodes[2]
                @test elements[1].v3 === nodes[3]
                @test elements[1].v4 === nodes[4]
                @test elements[2].v1 === nodes[4]
                @test elements[2].v2 === nodes[3]
                @test elements[2].v3 === nodes[2]
                @test elements[2].v4 === nodes[1]
            end
        end
    end
end
