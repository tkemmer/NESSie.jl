const testtypes = (Float64, Float32)

#=
    Utility function to
    - Create a temporary file,
    - Invoke a given function that presumably writes to the same file,
    - Clean up the temporary file, and
    - Return the file's full content.

    @param f
        Function f(fh::IOStream) that fills the file represented by fh
    @return String
=#
function readback(f::Function)
    mktemp() do _, fh
        f(fh)
        seekstart(fh)
        strip(join(readlines(fh), "\n"))
    end
end
