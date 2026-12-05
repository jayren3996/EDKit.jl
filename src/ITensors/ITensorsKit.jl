#=---------------------------------------------------------------------------------------------------
Conversion
Due to julia's column major convention, the conversion between tensor and vector is not straight-
forward. It is basically a reshape and permute indices.
---------------------------------------------------------------------------------------------------=#
"""
    vec2tensor!(dest, v)

Convert vector `v` to tensor, with row-major convention.

Arguments:
- `dest`: destination tensor to overwrite.
- `v`: flat input vector.

Returns:
- The mutated tensor `dest`.

Notes:
- EDKit interprets vectors in row-major physical-site order before converting to
  Julia's column-major array layout.
"""
function vec2tensor!(dest::Array, v::AbstractVector)
    T = reshape(v, size(dest))
    permutedims!(dest, T, ndims(dest):-1:1)
end
#----------------------------------------------------------------------------------------------------
"""
    vec2tensor(v; base=2)

Convert vector `v` to tensor, with row-major convention.

Arguments:
- `v`: flat vector of length `base^L`.
- `base`: local dimension used to infer `L`.

Returns:
- An `L`-index dense tensor whose entries correspond to `v` in EDKit's ordering
  convention.
"""
function vec2tensor(v::AbstractVector; base::Integer=2)
    L = round(Int, log(base, length(v)))
    @assert base^L == length(v) "Dimension not right."
    T = Array{eltype(v), L}(undef, fill(base, L)...)
    vec2tensor!(T, v)
end
