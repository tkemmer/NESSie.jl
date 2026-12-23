@testset "readstl" begin
    for T in testtypes
        # empty system
        model = Model{T, Triangle{T}}()
        mktemp() do fname, fh
            Format.writestl(fh, model)
            seekstart(fh)
            model2 = Format.readstl(fh, T)
            @test model == model2
        end

        # small system
        nodes = Vector{T}[[0, 0, 0], [0, 0, 3], [0, 3, 0], [1, -3, 3]]
        model = Model(
            nodes,
            Triangle{T}[
                Triangle(nodes[1], nodes[2], nodes[3]),
                Triangle(nodes[1], nodes[4], nodes[2])
            ]
        )
        mktemp() do fname, fh
            Format.writestl(fh, model)
            seekstart(fh)
            model2 = Format.readstl(fh, T)
            @test model == model2
        end

        mktemp() do fname, _
            Format.writestl(fname, model)
            model2 = Format.readstl(fname, T)
            @test model == model2
        end
    end
end

@testset "writestl" begin
    for T in testtypes
        # empty system
        model = Model{T, Triangle{T}}()
        mktemp() do _, fh
            Format.writestl(fh, model)
            seekstart(fh)
            @test [read(fh, UInt8) for _ in 1:80] ≈ zeros(Float32, 80)
            @test read(fh, UInt32) == 0
            @test_throws EOFError read(fh, UInt8)
        end

        # small system
        nodes = Vector{T}[[0, 0, 0], [0, 0, 3], [0, 3, 0], [1, -3, 3]]
        model = Model(
            nodes,
            Triangle{T}[
                Triangle(nodes[1], nodes[2], nodes[3]),
                Triangle(nodes[1], nodes[4], nodes[2])
            ]
        )
        mktemp() do _, fh
            Format.writestl(fh, model)
            seekstart(fh)
            @test [read(fh, UInt8) for _ in 1:80] ≈ zeros(Float32, 80)
            @test read(fh, UInt32) == 2
            for elem in model.elements
                @test [read(fh, Float32) for _ in 1:3] ≈ elem.normal
                @test [read(fh, Float32) for _ in 1:3] ≈ elem.v1
                @test [read(fh, Float32) for _ in 1:3] ≈ elem.v2
                @test [read(fh, Float32) for _ in 1:3] ≈ elem.v3
                @test read(fh, UInt16) == zero(UInt16)
            end
            @test_throws EOFError read(fh, UInt8)
        end
    end
end

@testset "readstl/writestl (IOBuffer)" begin
    for T in testtypes
        nodes = Vector{T}[[0, 0, 0], [0, 0, 3], [0, 3, 0], [1, -3, 3]]
        model = Model(
            nodes,
            Triangle{T}[
                Triangle(nodes[1], nodes[2], nodes[3]),
                Triangle(nodes[1], nodes[4], nodes[2])
            ]
        )
        buf = IOBuffer()
        @test Format.writestl(buf, model) === nothing
        @test position(buf) == 80 + 4 + 2 * 50
        seekstart(buf)
        @test Format.readstl(buf, T) == model
    end
end
