#-------------------------------------------------------------------------------------------------------------------------
# Level statistics
#-------------------------------------------------------------------------------------------------------------------------
export gapratio, meangapratio
"""
    gapratio(E::AbstractVector{<:Real})

Compute adjacent-gap ratios from a sorted energy spectrum `E`.

For consecutive level spacings `δ_n = E[n+1] - E[n]`, this returns the vector
with entries `min(δ_n, δ_{n+1}) / max(δ_n, δ_{n+1})`.

The input should already be sorted in ascending order.
"""
function gapratio(E::AbstractVector{<:Real}; sorted::Bool=true)
    Es = sorted ? E : sort(E)
    Float64[_gap_ratio(Es, i) for i in _gap_indices(Es)]
end

_gap_indices(E) = firstindex(E):lastindex(E)-2
@inline function _gap_ratio(E, i)
    @inbounds lo, hi = minmax(E[i+1] - E[i], E[i+2] - E[i+1])
    iszero(hi) ? NaN : Float64(lo / hi)
end

"""
    meangapratio(E::AbstractVector{<:Real})

Return the mean adjacent-gap ratio of a sorted spectrum `E`.

Only defined adjacent-gap ratios contribute to the mean.
"""
function meangapratio(E::AbstractVector{<:Real}; sorted::Bool=true)
    Es = sorted ? E : sort(E)
    length(Es) < 3 && return NaN
    # Reduce in blocks without storing the ratios. Pairwise addition avoids
    # a long serial sum for large spectra.
    combine(a, b) = (a[1] + b[1], a[2] + b[2])
    total, count = mapreduce(combine, _gap_indices(Es)) do i
        r = _gap_ratio(Es, i)
        isnan(r) ? (0.0, 0) : (r, 1)
    end
    iszero(count) ? NaN : total / count
end

#-------------------------------------------------------------------------------------------------------------------------
# LinearAlgebra
#-------------------------------------------------------------------------------------------------------------------------
_expm_scale(nrm) = nrm > 0.5 ? ceil(Int, log2(nrm)) + 1 : 0

"""
    expm(A; order::Integer=10)

Approximate `exp(A)` using a truncated Taylor expansion of the given order.

This routine is lightweight and convenient for small matrices, but it is not
intended to replace the more numerically robust algorithms in dedicated linear
algebra packages.

Returns:
- An approximation to the matrix exponential of `A`.
"""
function expm(A; order::Integer=10)
    order > 0 || throw(ArgumentError("order must be positive."))
    s = _expm_scale(opnorm(A, 1))
    B = A / (2.0^s)
    mat = I + B / order
    k = order - 1
    while k > 0
        mat = B * mat
        mat ./= k
        mat += I
        k -= 1
    end
    for _ in 1:s
        mat = mat * mat
    end
    mat
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    expv(A, v::AbstractVecOrMat; order=10, λ=1)

Approximate `exp(λA) * v` with repeated applications of a scaled, fixed-order
Taylor polynomial. The computation uses matrix-vector or matrix-block products
and work arrays shaped like `v`. It requires the 1-norm of `A` for scaling.
For Hamiltonian propagation with adaptive error control, use [`timeevolve`](@ref).
"""
function expv(A, v::AbstractVecOrMat; order::Integer=10, λ::Number=1)
    order > 0 || throw(ArgumentError("order must be positive."))
    n = LinearAlgebra.checksquare(A)
    n == size(v, 1) || throw(DimensionMismatch("Expected $n rows in v; got $(size(v, 1))."))
    T = promote_type(Float64, eltype(A), eltype(v), typeof(λ))
    result = Array{T}(v)
    (iszero(λ) || isempty(result)) && return result

    scale = _expm_scale(abs(λ) * opnorm(A, 1))
    scale < 8 * sizeof(Int) - 1 ||
        throw(ArgumentError("The exponential action requires too many Taylor steps."))
    steps = one(Int) << scale
    h = T(λ) / steps
    term = similar(result)
    next_term = similar(result)
    for _ in 1:steps
        copyto!(term, result)
        for j in 1:order
            mul!(next_term, A, term, h / j, zero(h))
            result .+= next_term
            term, next_term = next_term, term
        end
    end
    result
end

#-----------------------------------------------------------------------------------------------------
# State
#-----------------------------------------------------------------------------------------------------
export productstate
"""
    productstate(v::AbstractVector{<:Integer}, B::AbstractBasis; normalize=true)

Project the product configuration `v` onto basis `B`. The digits of `v`
are local state labels and must start at zero.

By default, return the normalized projection, preserving its sector phase.
A configuration with zero projection raises an error. With
`normalize=false`, return the physical projection `E' * |v⟩`, where `E`
embeds `B` into the full product space. The squared norm then gives the sector
weight, including zero for excluded configurations.
"""
function productstate(v::AbstractVector{<:Integer}, B::AbstractBasis; normalize::Bool=true)
    length(v) == length(B.dgt) ||
        throw(DimensionMismatch("Configuration length $(length(v)) does not match basis length $(length(B.dgt))."))
    _check_product_digits(v, B.B)
    dgt = similar(B.dgt)
    dgt .= v
    coeff, row = _projected_amplitude(B, dgt)
    s = zeros(float(eltype(B)), size(B, 1))
    if iszero(coeff)
        normalize && error("Product configuration $(collect(v)) has zero projection in the requested sector.")
    else
        s[row] = normalize ? coeff / abs(coeff) : coeff
    end
    s
end

function _check_product_digits(v, base::Integer)
    all(d -> 0 <= d < base, v) ||
        throw(ArgumentError("Product configuration digits must be in 0:$(base - 1)."))
end

function _check_product_digits(v, base::AbstractVector)
    all(0 <= digit < dim for (digit, dim) in zip(v, base)) ||
        throw(ArgumentError("Product configuration digits must fit the local dimensions."))
end
