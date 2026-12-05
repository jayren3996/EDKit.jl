"""
Convert a matrix to an ITensor operator

Arguments:
- `mat`: local operator matrix.
- `s...`: ITensor site indices describing the target Hilbert spaces.

Returns:
- An `ITensor` operator with bra/ket site structure compatible with `op`.
"""
function mat2op(mat::AbstractMatrix, s::Index...)
    L = length(s)
    d = space(s[1])
    dense = mat isa Matrix ? mat : Matrix(mat)
    T = reshape(dense, fill(d, 2L)...)
    Tp = permutedims(T, [L:-1:1; 2L:-1:L+1])
    op(Tp, s...)
end
#----------------------------------------------------------------------------------------------------
"""
Convert a ITensor operator to a matrix

Returns:
- The dense matrix representation of `o` in the site ordering supplied by
  `s...`.
"""
function op2mat(o::ITensor, s::Index...)
    rs = reverse(s)
    T = Array(o, adjoint.(rs)..., rs...)
    N = space(s[1]) ^ length(s)
    reshape(T, N, N)
end
