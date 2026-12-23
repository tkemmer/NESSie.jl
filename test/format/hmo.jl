@testset "readhmo" begin
    testfiles = (("test/empty", (0, 0, 0)), ("test/simple.hmo", (3, 2, 2)))
    for (fname, len) in testfiles, fn in ("single", "bulk"), T in testtypes
        open(nessie_data_path(fname)) do fh
            nodes = (); elements = (); charges = ()
            if fn == "single"
                # check single methods (atstart=false)
                nodes = Format.readhmo_nodes(fh, T)
                elements = Format.readhmo_elements(fh, nodes)
                charges = Format.readhmo_charges(fh, T)
            elseif fn == "bulk"
                # check bulk method (implicit single methods with atstart=true)
                model = Format.readhmo(fh, T)
                nodes, elements, charges = (model.nodes, model.elements, model.charges)
            end
            # check return types
            @test typeof(nodes) == Vector{Vector{T}}
            @test typeof(elements) == Vector{Triangle{T}}
            @test typeof(charges) == Vector{Charge{T}}
            # check lengths
            @test length(nodes) == len[1]
            @test length(elements) == len[2]
            @test length(charges) == len[3]

            # check content
            if fname == "test/simple.hmo"
                @test nodes[1] == T[0, 0, 0]
                @test nodes[2] == T[1, 2, 3]
                @test nodes[3] == T[-2.00001, 1.337, 42]
                @test elements[1].v1 === nodes[1]
                @test elements[1].v2 === nodes[2]
                @test elements[1].v3 === nodes[3]
                @test elements[2].v1 === nodes[2]
                @test elements[2].v2 === nodes[3]
                @test elements[2].v3 === nodes[1]
                @test charges[1].pos == T[1, 2, 3]
                @test charges[1].val == T(999)
                @test charges[2].pos == T[-2.00001, 1.337, 42]
                @test charges[2].val == T(-999.9)
            end
        end
    end
end

@testset "writehmo" begin
    for T in testtypes
        # empty model
        model = Model{T, Triangle{T}}()
        mktemp() do fname, fh
            Format.writehmo(fh, model)
            seekstart(fh)
            model2 = Format.readhmo(fh, T)
            @test model == model2
        end

        # small model
        nodes = Vector{T}[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        elements = Triangle{T}[
            Triangle(nodes[1], nodes[2], nodes[3]),
            Triangle(nodes[1], nodes[3], nodes[4])
        ]
        charges = Charge{T}[
            Charge(T[0, 0, 0, 1]...),
            Charge(T[1, 1, 1, -1]...)
        ]
        model = Model(nodes, elements, charges)

        mktemp() do fname, fh
            Format.writehmo(fh, model)
            seekstart(fh)
            model2 = Format.readhmo(fh, T)
            @test model == model2
        end

        mktemp() do fname, _
            Format.writehmo(fname, model)
            model2 = Format.readhmo(fname, T)
            @test model == model2
        end
    end
end

@testset "readhmo/writehmo (IOBuffer)" begin
    for T in testtypes
        model = Format.readhmo(nessie_data_path("test/simple.hmo"), T)

        # reading from an in-memory buffer
        buf = IOBuffer(read(nessie_data_path("test/simple.hmo")))
        @test Format.readhmo(buf, T) == model

        # writing to an in-memory buffer
        buf = IOBuffer()
        @test Format.writehmo(buf, model) === nothing
        seekstart(buf)
        @test Format.readhmo(buf, T) == model
    end
end
