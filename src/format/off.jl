# =========================================================================================
"""
    readoff(stream::IOStream, ::Type{T}=Float64)

Reads a surface model from the given OFF file.

!!! note
    This file type does not support charge models! Hence, the charge list of the returning
    `Model` object is empty and has to be set separately.

# Specification
<http://www.geomview.org/docs/html/OFF.html>

# Return type
[`Model{T, Triangle{T}}`](@ref)

# Alias

    readoff(fname::AbstractString, ::Type{T}=Float64)

Reads the model using a file name rather than a `IOStream` object.
"""
@inline function readoff(stream::IOStream, ::Type{T}=Float64) where T
    _readoff(Stream{format"OFF"}(stream), T)
end

@inline function readoff(fname::AbstractString, ::Type{T}=Float64) where T
    _readoff(File{format"OFF"}(fname), T)
end

@inline function _readoff(f, ::Type{T}) where T <: AbstractFloat
    Model(load(f; pointtype = _pointtype(T)))
end


# =========================================================================================
"""
    writeoff(stream::IOStream, model::Model{T, Triangle{T}})

Creates an OFF file from a given surface model.

# Specification
<http://www.geomview.org/docs/html/OFF.html>

# Return type
`Nothing`

# Alias

    writeoff(fname::AbstractString, model::Model{T, Triangle{T}})

Creates the OFF file by name rather than `IOStream` object.
"""
@inline function writeoff(stream::IOStream, model::Model{T, Triangle{T}}) where T
    # MeshIO closes the stream after writing, which is not ours to close
    _writeoff(Stream{format"OFF"}(_NonClosingIO(stream)), model)
end

@inline function writeoff(fname::AbstractString, model::Model{T, Triangle{T}}) where T
    _writeoff(File{format"OFF"}(fname), model)
end

@inline function _writeoff(f, model::Model{T, Triangle{T}}) where T
    save(f, GeometryBasics.mesh(model))
end


# =========================================================================================
"""
    _NonClosingIO{S <: IO} <: IO

Write-only wrapper for an `IO` object that forwards all writes to it but ignores `close`.
"""
struct _NonClosingIO{S <: IO} <: IO
    io::S
end

@inline Base.write(w::_NonClosingIO, x::UInt8) = write(w.io, x)
@inline Base.unsafe_write(w::_NonClosingIO, p::Ptr{UInt8}, n::UInt) = unsafe_write(w.io, p, n)
@inline Base.isopen(w::_NonClosingIO) = isopen(w.io)
@inline Base.iswritable(w::_NonClosingIO) = iswritable(w.io)
@inline Base.close(::_NonClosingIO) = nothing
