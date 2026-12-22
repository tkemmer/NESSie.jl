module NESSieFillArraysExt

using NESSie.BEM:
    _ImplicitTriangleMatrix,
    _ImplicitTriangleQuadMatrix,
    LocalSystemMatrix,
    NonlocalSystemMatrix
using FillArrays: AbstractZeros, Zeros

# Multiplications with zero vectors would otherwise be ambiguous between our `Base.:*`
# methods and FillArrays' `*(::AbstractMatrix{T}, ::AbstractZeros{T, 1})`

@inline function _mul_zeros(A::AbstractMatrix{T}, x::AbstractZeros{T, 1}) where T
    size(A, 2) == length(x) || throw(DimensionMismatch(
        "matrix A has dimensions $(size(A)), vector x has length $(length(x))"
    ))
    Zeros{T}(size(A, 1))
end

function Base.:*(
    A::_ImplicitTriangleMatrix{T},
    x::AbstractZeros{T, 1}
) where T
    _mul_zeros(A, x)
end

function Base.:*(
    A::_ImplicitTriangleQuadMatrix{T},
    x::AbstractZeros{T, 1}
) where T
    _mul_zeros(A, x)
end

function Base.:*(
    A::LocalSystemMatrix{T},
    x::AbstractZeros{T, 1}
) where T
    _mul_zeros(A, x)
end

function Base.:*(
    A::NonlocalSystemMatrix{T},
    x::AbstractZeros{T, 1}
) where T
    _mul_zeros(A, x)
end

end # module
