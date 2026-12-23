@testset "readpqr" begin
    testfiles = (("test/empty", 0), ("test/simple.pqr", 2))
    for (fname, len) in testfiles, T in testtypes
        open(nessie_data_path(fname)) do fh
            charges = Format.readpqr(fh, T)

            @test typeof(charges) == Vector{Charge{T}}
            @test length(charges) == len
            if fname == "test/simple.pqr"
                @test charges[1].pos == T[-17.108, 25.866, 23.850]
                @test charges[1].val == T(0.1812)
                @test charges[2].pos == T[-16.775, 27.193, 23.310]
                @test charges[2].val == T(0.0034)
            end
        end
    end
end

@testset "readpqr (IOBuffer)" begin
    for T in testtypes
        charges = Format.readpqr(nessie_data_path("test/simple.pqr"), T)
        buf = IOBuffer(read(nessie_data_path("test/simple.pqr")))
        @test Format.readpqr(buf, T) == charges
    end
end
