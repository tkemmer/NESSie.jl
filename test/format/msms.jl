@testset "readmsms" begin
    testfiles = (
        ("test/empty", "test/empty", (0, 0)),
        ("test/simple.vert", "test/simple.face", (3, 2))
    )
    for (fnamev, fnamef, len) in testfiles, fn in ("single", "bulk"), T in testtypes
        fv = open(nessie_data_path(fnamev))
        ff = open(nessie_data_path(fnamef))
        try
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
            if fnamev == "test/simple.vert"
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
        finally
            close(fv)
            close(ff)
        end
    end
end

@testset "readmsms (file name)" begin
    for T in testtypes
        # file extensions are appended automatically
        model = Format.readmsms(nessie_data_path("test/simple"), T)
        @test model isa Model{T, Triangle{T}}
        @test model.nodes == Vector{T}[[0, 0, 0], [1, 2, 3], [-2.00001, 1.337, 42]]
        @test length(model.elements) == 2
        @test model.elements[1].v1 === model.nodes[1]
        @test model.elements[1].v2 === model.nodes[2]
        @test model.elements[1].v3 === model.nodes[3]
        @test model.elements[2].v1 === model.nodes[2]
        @test model.elements[2].v2 === model.nodes[3]
        @test model.elements[2].v3 === model.nodes[1]
    end

    # default type
    @test Format.readmsms(nessie_data_path("test/simple")) isa Model{Float64, Triangle{Float64}}
end

@testset "readmsms (IOBuffer)" begin
    for T in testtypes
        model = Format.readmsms(nessie_data_path("test/simple"), T)
        fv = IOBuffer(read(nessie_data_path("test/simple.vert")))
        ff = IOBuffer(read(nessie_data_path("test/simple.face")))
        @test Format.readmsms(fv, ff, T) == model
    end
end
