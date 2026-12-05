"""
Operator

Construction and application of EDKit many-body operators.

This file defines the central `Operator` abstraction together with the helpers
that:
- build it from local terms,
- apply it matrix-free to vectors and matrices,
- convert it into dense or sparse explicit matrices,
- and create common local operators such as Pauli/spin products.
"""
#---------------------------------------------------------------------------------------------------
export operator, trans_inv_operator, sparse!, clear_sparse_cache!

# The first site (for two-endpoint terms) and the last site carry the
# endpoint matrix. All other sites are unchanged and contribute parity.
struct _JWLocalMatrix{T<:Number} <: AbstractMatrix{T}
    endpoint::SparseMatrixCSC{T, Int}
    span::Int
    prefix::Bool

    function _JWLocalMatrix(endpoint::SparseMatrixCSC{T, Int}, span::Int, prefix::Bool) where T
        span < 8sizeof(Int) - 1 || throw(ArgumentError(
            "A Jordan–Wigner string on $span modes exceeds the local matrix dimension supported by Int."))
        new{T}(endpoint, span, prefix)
    end
end

size(M::_JWLocalMatrix) = (1 << M.span, 1 << M.span)
Base.iszero(M::_JWLocalMatrix) = iszero(M.endpoint)
SparseArrays.nnz(M::_JWLocalMatrix) = nnz(M.endpoint) * (size(M, 2) ÷ size(M.endpoint, 2))

@inline _jw_endpoint_index(state, left, right) =
    ((iszero(state & left) ? 0 : 2) | (iszero(state & right) ? 0 : 1)) + 1

@inline function _jw_local_parts(M::_JWLocalMatrix, state::Integer)
    left = M.prefix ? 0 : 1 << (M.span - 1)
    _jw_endpoint_index(state, left, 1), state & ~(left | 1)
end

@inline function Base.getindex(M::_JWLocalMatrix{T}, i::Int, j::Int) where T
    @boundscheck checkbounds(M, i, j)
    row, bra = _jw_local_parts(M, i - 1)
    col, ket = _jw_local_parts(M, j - 1)
    bra == ket || return zero(T)
    value = M.endpoint[row, col]
    isodd(count_ones(ket)) ? -value : value
end

@inline function _foreach_jw_bit_transition(f, endpoint, transitions, state, left, right, parity_mask)
    odd = isodd(count_ones(state & parity_mask))
    unchanged = state & ~(left | right)
    rows, vals = rowvals(endpoint), nonzeros(endpoint)
    @inbounds for (k, p) in enumerate(transitions)
        bits = rows[p] - 1
        row = unchanged | (iszero(bits & 2) ? 0 : left) | (iszero(bits & 1) ? 0 : right)
        f(k, row + 1, odd ? -vals[p] : vals[p])
    end
end

function SparseArrays.sparse(M::_JWLocalMatrix{T}) where T
    dim = size(M, 2)
    columns = Vector{Int}(undef, dim + 1)
    rows = Vector{Int}(undef, nnz(M))
    values = Vector{T}(undef, length(rows))
    left = M.prefix ? 0 : 1 << (M.span - 1)
    parity_mask = (dim - 1) & ~(left | 1)
    k = 1
    @inbounds for col in 1:dim
        columns[col] = k
        state = col - 1
        transitions = nzrange(M.endpoint, _jw_endpoint_index(state, left, 1))
        isempty(transitions) && continue
        start = k - 1
        _foreach_jw_bit_transition(M.endpoint, transitions, state, left, 1, parity_mask) do offset, row, value
            @inbounds rows[start + offset] = row
            @inbounds values[start + offset] = value
        end
        k += length(transitions)
    end
    columns[end] = k
    SparseMatrixCSC(dim, dim, columns, rows, values)
end

*(c::Number, M::_JWLocalMatrix) = _JWLocalMatrix(c * M.endpoint, M.span, M.prefix)
/(M::_JWLocalMatrix, c::Number) = _JWLocalMatrix(M.endpoint / c, M.span, M.prefix)
-(M::_JWLocalMatrix) = _JWLocalMatrix(-M.endpoint, M.span, M.prefix)
LinearAlgebra.adjoint(M::_JWLocalMatrix) = _JWLocalMatrix(sparse(M.endpoint'), M.span, M.prefix)
function +(a::_JWLocalMatrix, b::_JWLocalMatrix)
    a.span == b.span && a.prefix == b.prefix ||
        throw(DimensionMismatch("Jordan–Wigner term layouts must match."))
    _JWLocalMatrix(a.endpoint + b.endpoint, a.span, a.prefix)
end

_local_matrix(M::AbstractMatrix) = sparse(M)
_local_matrix(M::_JWLocalMatrix) = M
_convert_local_matrix(::Type{T}, M::SparseMatrixCSC) where T =
    convert(SparseMatrixCSC{T, Int}, M)
_convert_local_matrix(::Type{T}, M::_JWLocalMatrix) where T =
    _JWLocalMatrix(_convert_local_matrix(T, M.endpoint), M.span, M.prefix)
_term_layout(::AbstractMatrix) = 0
_term_layout(M::_JWLocalMatrix) = M.prefix ? 1 : 2
_local_column_nnz_hint(M::SparseMatrixCSC) = cld(nnz(M), size(M, 2))
_local_column_nnz_hint(M::_JWLocalMatrix) = _local_column_nnz_hint(M.endpoint)

"""
    Operator{Tv}

Many-body operator stored as a sum of local terms on a chosen basis.

Each local matrix `M[n]` acts on lattice sites `I[n]`. Local matrices are
stored sparsely, with compact storage for Jordan–Wigner strings. The basis
`B` controls how each action is embedded into the full Hilbert space.
"""
struct Operator{Tv<:Number, Tb<:AbstractBasis, Tm<:AbstractMatrix{Tv}}
    M::Vector{Tm}
    I::Vector{Vector{Int}}
    B::Tb
end
Operator{Tv, Tb}(M, I, B) where {Tv, Tb} = Operator{Tv, Tb, SparseMatrixCSC{Tv, Int}}(M, I, B)

# Prepared local action. The kernel owns snapshots of the local terms.
struct MatrixFreeOperator{T,K}
    dims::Tuple{Int,Int}
    kernel::K
end
size(A::MatrixFreeOperator) = A.dims
size(A::MatrixFreeOperator, i::Integer) = i > 2 ? 1 : A.dims[i]
eltype(::MatrixFreeOperator{T}) where T = T
(A::MatrixFreeOperator)(x::AbstractVector) = A * x
Base.show(io::IO, A::MatrixFreeOperator) =
    print(io, size(A, 1), "×", size(A, 2), " matrix-free operator (", eltype(A), ")")

_has_jw_parity(opt::Operator) = !(eltype(opt.M) <: SparseMatrixCSC)
_term_eltype(::Operator{Tv}) where Tv = Tv
#---------------------------------------------------------------------------------------------------
eltype(opt::Operator{Tv, Tb}) where Tv where Tb = promote_type(Tv, eltype(opt.B))
length(opt::Operator) = length(opt.M)
size(opt::Operator) = size(opt.B)
size(opt::Operator, i::Integer) = size(opt.B, i)
function Base.display(opt::Operator)
    println("Operator of size $(size(opt)) with $(length(opt)) terms.")
end
#---------------------------------------------------------------------------------------------------
"""
    operator(mats::AbstractVector{<:AbstractMatrix}, inds::AbstractVector{<:AbstractVector}, B::AbstractBasis)

Construct an [`Operator`](@ref) from local matrices and the sites they act on.

Arguments:
- `mats`: local operator matrices.
- `inds`: site lists matching `mats`, using 1-based site labels.
- `B`: basis in which the operator should act.

Terms with matching site patterns and matrix layouts are merged by summing
their local matrices.
For a reduced basis with embedding `E`, the resulting operator represents
`E' * H * E`. With `DoubleBasis(target, source)`, it represents the block
`E_target' * H * E_source`.

Examples:
```julia
mat = spin((1.0, "xx"), (1.0, "yy"))
H = operator(fill(mat, L), [[i, mod(i, L) + 1] for i in 1:L], TensorBasis(L=L))
```
"""
function operator(mats::AbstractVector{<:AbstractMatrix}, inds::AbstractVector{<:AbstractVector}, B::AbstractBasis)
    num = length(mats)
    num == length(inds) || throw(DimensionMismatch("Expected $num site lists; got $(length(inds))."))
    dtype = isempty(mats) ? eltype(eltype(mats)) : promote_type(eltype.(mats)...)
    dtype <: Number || (dtype = Float64)
    has_jw = any(m -> m isa _JWLocalMatrix, mats)
    csc = SparseMatrixCSC{dtype, Int}
    term_type = has_jw ? Union{csc, _JWLocalMatrix{dtype}} : csc
    M = Vector{term_type}(undef, num)
    I = Vector{Vector{Int}}(undef, num)
    N = 0
    slot = has_jw ? Dict{Tuple{Vector{Int}, Int}, Int}() : Dict{Vector{Int}, Int}()
    for i = 1:num
        ind = inds[i]
        all(site -> 1 <= site <= length(B), ind) ||
            throw(ArgumentError("Local operator sites must be in 1:$(length(B))."))
        allunique(ind) || throw(ArgumentError("Local operator sites must be distinct."))
        dim = B.B isa Integer ? B.B^length(ind) : prod(site -> B.B[site], ind; init=1)
        size(mats[i]) == (dim, dim) || throw(DimensionMismatch(
            "Operator on sites $ind requires a $dim × $dim local matrix; got $(size(mats[i]))."))
        iszero(mats[i]) && continue
        sites = Vector{Int}(ind)
        mat = _local_matrix(mats[i])
        key = has_jw ? (sites, _term_layout(mat)) : sites
        pos = get(slot, key, 0)
        if iszero(pos)
            N += 1
            I[N] = sites
            M[N] = _convert_local_matrix(dtype, mat)
            slot[key] = N
        else
            M[pos] += mat
        end
    end
    deleteat!(M, N+1:num)
    deleteat!(I, N+1:num)
    Operator(M, I, B)
end

function operator(mats::AbstractVector{<:AbstractMatrix}, inds::AbstractVector{<:AbstractVector}, L::Integer)
    base = find_base(size(mats[1], 1), length(inds[1]))
    basis = TensorBasis(L=L, base=base)
    operator(mats, inds, basis)
end
operator(mats::AbstractVector{<:AbstractMatrix}, inds::AbstractVector{<:Integer}, C) = operator(mats, [[i] for i in inds], C)
operator(mats::AbstractVector{<:AbstractMatrix}, L::Integer) = operator(mats, [[i] for i in 1:L], L)
operator(mats::AbstractVector{<:AbstractMatrix}, B::AbstractBasis) = operator(mats, [[i] for i in 1:length(B.dgt)], B)
operator(mat::AbstractMatrix, ind::AbstractVector{<:Integer}, C) = operator([mat], [ind], C)
#---------------------------------------------------------------------------------------------------
"""
    trans_inv_operator(mat::AbstractMatrix, ind, basis_or_length)

Construct a translationally invariant operator by translating one local term
around the lattice.

`ind` specifies the support of the seed term, for example `1:2` for a nearest-
neighbor bond term. The function then generates all translated copies with
periodic boundary conditions and sums them into a single [`Operator`](@ref).

This accepts either a concrete basis or just a system size `L`.
"""
function trans_inv_operator(mat::AbstractMatrix, ind::AbstractVector{<:Integer}, B::AbstractBasis)
    L = length(B.dgt)
    smat = sparse(mat)
    mats = fill(smat, L)
    inds = [mod.(ind .+ i, L) .+ 1 for i = -1:L-2]
    operator(mats, inds, B)
end

function trans_inv_operator(mat::AbstractMatrix, ind::AbstractVector{<:Integer}, L::Integer)
    base = find_base(size(mat, 1), length(ind))
    B = TensorBasis(L=L, base=base)
    trans_inv_operator(mat, ind, B)
end

trans_inv_operator(mat::AbstractMatrix, M::Integer, C) = trans_inv_operator(mat, 1:M, C)
#---------------------------------------------------------------------------------------------------
*(c::Number, opt::Operator) = operator(c .* opt.M, opt.I, opt.B)
*(opt::Operator, c::Number) = c * opt
/(opt::Operator, c::Number) = operator(opt.M ./ c, opt.I, opt.B)
# Product bases can be compared directly. Other reduced bases must be shared.
function _same_operator_basis(a::AbstractBasis, b::AbstractBasis)
    a === b && return true
    a isa TensorBasis && b isa TensorBasis && return length(a) == length(b) && a.B == b.B
    a isa MixedTensorBasis && b isa MixedTensorBasis && return a.B == b.B
    a isa ProjectedBasis && b isa ProjectedBasis && return length(a) == length(b) && a.B == b.B && a.I == b.I
    false
end
_same_operator_basis(a::DoubleBasis, b::DoubleBasis) =
    _same_operator_basis(a.B1, b.B1) && _same_operator_basis(a.B2, b.B2)

function +(opt1::Operator, opt2::Operator)
    _same_operator_basis(opt1.B, opt2.B) || throw(ArgumentError(
        "Operator addition requires matching target and source coordinates; reuse the same reduced basis objects."))
    mats = vcat(opt1.M, opt2.M)
    inds = vcat(opt1.I, opt2.I)
    operator(mats, inds, opt1.B)
end
+(opt1::Operator, ::Nothing) = opt1
+(::Nothing, opt1::Operator) = opt1
-(opt::Operator) = operator(-opt.M, opt.I, opt.B)
-(opt1::Operator, opt2::Operator) = opt1 + (-opt2)
#---------------------------------------------------------------------------------------------------
function LinearAlgebra.adjoint(opt::Operator)
    M = adjoint.(opt.M)
    B = opt.B isa DoubleBasis ? DoubleBasis(opt.B.B2, opt.B.B1) : opt.B
    operator(M, opt.I, B)
end
#---------------------------------------------------------------------------------------------------
"""
    find_base(a, b)

Infer the local on-site dimension from a local operator acting on `b` sites.

Arguments:
- `a`: matrix dimension of the local operator.
- `b`: number of sites the local operator acts on.

Returns:
- The local base `D` satisfying `D^b == a`.

An error is thrown when no integer base is compatible with the given local
operator dimension.
"""
function find_base(a::Integer, b::Integer)
    isone(b) && return a
    for i in 2:a
        i^b == a && return i
    end
    error("Incompatible dimension: ($a, $b).")
end

#---------------------------------------------------------------------------------------------------
# Operator to matrices
#---------------------------------------------------------------------------------------------------
export addto!

struct SparseTripletAccumulator{Tv, Ti<:Integer}
    rows::Vector{Ti}
    cols::Vector{Ti}
    vals::Vector{Tv}
end

function SparseTripletAccumulator(::Type{Tv}, ::Type{Ti}=Int; sizehint::Integer=0) where {Tv, Ti<:Integer}
    rows = Vector{Ti}()
    cols = Vector{Ti}()
    vals = Vector{Tv}()
    if sizehint > 0
        sizehint!(rows, sizehint)
        sizehint!(cols, sizehint)
        sizehint!(vals, sizehint)
    end
    SparseTripletAccumulator{Tv, Ti}(rows, cols, vals)
end

function _sparse_triplet_sizehint(opt::Operator)
    per_column = 0
    limit = 1_000_000
    for M in opt.M
        # A product state uses one local column of each term. Counting every
        # entry can vastly overestimate the output for long sparse supports.
        per_column += _local_column_nnz_hint(M)
        per_column >= limit && return limit
    end
    iszero(per_column) && return 0
    n = size(opt, 2)
    n >= cld(limit, per_column) ? limit : n * per_column
end

"""
    addto!(M::AbstractMatrix, opt::Operator)

Accumulate the matrix representation of `opt` into the preallocated array `M`.

This is useful when you want control over the output array type or want to reuse
existing storage instead of calling `Array(opt)` or `sparse(opt)`.
"""
function addto!(M::AbstractMatrix, opt::Operator)
    Base.require_one_based_indexing(M)
    size(M) == size(opt) || throw(DimensionMismatch("Expected a destination of size $(size(opt)); got $(size(M))."))
    (isempty(M) || isempty(opt.M)) && return M
    source, target = _operator_bases(opt.B)
    ws = _operator_workspace(opt, source, target)
    for j in axes(M, 2)
        _foreach_operator_column(opt, source, target, j, ws) do row, value
            M[row, j] += value
        end
    end
    M
end
#---------------------------------------------------------------------------------------------------
"""
    Array(opt::Operator)

Materialize `opt` as a dense matrix.

Returns:
- A newly allocated dense matrix of size `size(opt)`.

This is convenient for exact diagonalization, but may be prohibitively
expensive for large Hilbert spaces.
"""
function Array(opt::Operator)
    M = zeros(eltype(opt), size(opt))
    if size(M, 1) > 0 && size(M, 2) > 0
        addto!(M, opt)
    end
    M
end

Matrix(opt::Operator) = Array(opt)
#---------------------------------------------------------------------------------------------------
"""
    sparse(opt::Operator)

Materialize `opt` as an explicit sparse matrix.

Returns:
- A newly allocated sparse matrix of size `size(opt)`.

Compared with `Array(opt)`, this preserves sparsity but still constructs the
full operator explicitly.
"""
function SparseArrays.sparse(opt::Operator)
    Tv = eltype(opt)
    Ti = Int
    m, n = size(opt)
    (m == 0 || n == 0 || isempty(opt.M)) && return spzeros(Tv, m, n)

    source, target = _operator_bases(opt.B)
    representative = _uses_representative(opt, source, target)

    # Per-column work is much cheaper on the TensorBasis base-2 fast kernel
    # than on reduced bases, so the parallelization break-even is much higher
    # there. The min-cols-per-thread thresholds below were measured on a
    # Julia 1.12 / 8-thread workstation.
    min_cols_per_thread = _has_tensor_base2_kernel(source, target) ? 2048 : 256
    nt = min(Threads.nthreads(), max(1, n ÷ min_cols_per_thread))
    hint = _sparse_triplet_sizehint(opt)
    if nt == 1
        acc = SparseTripletAccumulator(Tv, Ti; sizehint=hint)
        ws = _operator_workspace(source, target, representative)
        _accumulate_columns!(acc, opt, 1:n, source, target, ws)
        return SparseArrays.sparse(acc.rows, acc.cols, acc.vals, m, n)
    end

    ni = dividerange(n, nt)
    accs = [SparseTripletAccumulator(Tv, Ti; sizehint=cld(hint, nt)) for _ in 1:nt]
    Threads.@threads for i in 1:nt
        local ws = _operator_workspace(source, target, representative)
        _accumulate_columns!(accs[i], opt, ni[i], source, target, ws)
    end
    rows, cols, vals = _merge_accumulators(accs)
    SparseArrays.sparse(rows, cols, vals, m, n)
end

function _accumulate_columns!(acc::SparseTripletAccumulator, opt::Operator, range, source, target, ws::W) where {W}
    for j in range
        _foreach_operator_column(opt, source, target, j, ws) do row, value
            iszero(value) && return
            push!(acc.rows, row)
            push!(acc.cols, j)
            push!(acc.vals, value)
        end
    end
end

function _merge_accumulators(accs::Vector{SparseTripletAccumulator{Tv, Ti}}) where {Tv, Ti}
    total = sum(length(a.rows) for a in accs)
    rows = Vector{Ti}(undef, total)
    cols = Vector{Ti}(undef, total)
    vals = Vector{Tv}(undef, total)
    offset = 0
    @inbounds for a in accs
        k = length(a.rows)
        copyto!(rows, offset + 1, a.rows, 1, k)
        copyto!(cols, offset + 1, a.cols, 1, k)
        copyto!(vals, offset + 1, a.vals, 1, k)
        offset += k
    end
    rows, cols, vals
end
#---------------------------------------------------------------------------------------------------
# Sparse-matrix cache for accelerated matrix multiplication
#---------------------------------------------------------------------------------------------------
const _SPARSE_CACHE = LRU{Operator, SparseMatrixCSC}(maxsize=8)

"""
    sparse!(opt::Operator) -> SparseMatrixCSC

Pre-compute and cache the sparse matrix representation of `opt`.

After calling `sparse!(opt)`, subsequent `*`, `mul`, and `mul!` calls
automatically use the cached sparse matrix for vector and matrix inputs.

The cache holds up to 8 operators (LRU eviction).  Call
[`clear_sparse_cache!`](@ref) when you no longer need the cached matrices
and want to reclaim memory.

!!! note "Snapshot semantics"
    `sparse!` snapshots the operator's contents at call time and keys the cache
    by object identity. Every public transformation (`c*opt`, `opt1+opt2`,
    `adjoint`, …) returns a fresh `Operator`, so this is transparent. The one
    exception is editing an operator's stored terms or supports *in place* after
    `sparse!`: subsequent `*`/`mul`/`mul!` will use the previously cached
    matrix. Call `sparse!(opt)` again to refresh it.

# When to use

Call `sparse!` when you plan to multiply the same operator by a matrix more
than once (e.g. applying H to a block of eigenvectors, or inside an
iterative solver).  The one-time cost of building the sparse matrix is
amortized over all subsequent multiplications.

# Memory cost

The cached sparse matrix stores one value and one `Int` per structural
nonzero, plus one `Int` per column. The estimates below assume
`ComplexF64` values.  For a typical Heisenberg
chain at half filling:

| System   | Basis dim | nnz     | Cache size |
|----------|-----------|---------|------------|
| L = 16   | 12 870    | 122 694 | ≈ 3 MiB    |
| L = 20   | 184 756   | 2.1 M   | ≈ 50 MiB   |

For very large systems where this overhead is prohibitive, skip `sparse!`
and rely on the matrix-free path instead.

# Example

```julia
H = trans_inv_operator(spin("xx","yy","zz"), 1:2, basis)

sparse!(H)             # one-time build + cache
result = H * states    # uses fast SpMM automatically
clear_sparse_cache!()  # free memory when done
```
"""
function sparse!(opt::Operator)
    S = sparse(opt)
    _SPARSE_CACHE[opt] = S
    S
end

"""
    clear_sparse_cache!()

Release all cached sparse matrices created by [`sparse!`](@ref).

Call this after you are done with cached operator multiplication to free the
memory occupied by the sparse representations.
"""
clear_sparse_cache!() = empty!(_SPARSE_CACHE)

_cached_sparse(opt::Operator) =
    get(_SPARSE_CACHE, opt, nothing)::Union{Nothing,SparseMatrixCSC{eltype(opt),Int}}
#---------------------------------------------------------------------------------------------------
LinearAlgebra.Hermitian(opt::Operator) = Array(opt) |> Hermitian
LinearAlgebra.Symmetric(opt::Operator) = Array(opt) |> Symmetric
LinearAlgebra.eigen(opt::Operator) = Array(opt) |> eigen
LinearAlgebra.eigvals(opt::Operator) = Array(opt) |>eigvals
LinearAlgebra.svd(opt::Operator) = Array(opt) |> svd
LinearAlgebra.svdvals(opt::Operator) = Array(opt) |> svdvals
#---------------------------------------------------------------------------------------------------
function _check_operator_input(opt, rhs)
    Base.require_one_based_indexing(rhs)
    size(rhs, 1) == size(opt, 2) || throw(DimensionMismatch(
        "Expected $(size(opt, 2)) source coordinates; got $(size(rhs, 1))."))
end

@inline function _apply_operator_column!(target::AbstractVector, opt, source, dest, j, ws, rhs, α)
    coeff = α * rhs[j]
    _foreach_operator_column(opt, source, dest, j, ws) do row, value
        target[row] += value * coeff
    end
end

@inline function _apply_operator_column!(target::AbstractMatrix, opt, source, dest, j, ws, rhs, α)
    _foreach_operator_column(opt, source, dest, j, ws) do row, value
        scaled = α * value
        @inbounds for k in axes(rhs, 2)
            target[row, k] += scaled * rhs[j, k]
        end
    end
end

function _apply_columns!(target, opt::Operator, range, rhs, α::Number=1,
                         source=_operator_bases(opt.B)[1], dest=_operator_bases(opt.B)[2])
    (isempty(target) || isempty(range) || isempty(opt.M)) && return target
    ws = _operator_workspace(opt, source, dest)
    _apply_columns!(target, opt, range, rhs, α, source, dest, ws)
end

function _apply_columns!(target, opt, range, rhs, α, source, dest, ws::W) where {W}
    for j in range
        _apply_operator_column!(target, opt, source, dest, j, ws, rhs, α)
    end
    target
end

"""
    mul!(target, opt::Operator, rhs)
    mul!(target, opt::Operator, rhs, α, β)

Write the operator action into a preallocated vector or matrix. The three-argument
form overwrites `target` with `opt * rhs`. The five-argument form computes
`target = α * opt * rhs + β * target`. Use `mul!(target, opt, rhs, 1, 1)`
to accumulate into the existing destination.
"""
mul!(target::AbstractVector, opt::Union{Operator,MatrixFreeOperator}, rhs::AbstractVector) = mul!(target, opt, rhs, true, false)
mul!(target::AbstractMatrix, opt::Union{Operator,MatrixFreeOperator}, rhs::AbstractMatrix) = mul!(target, opt, rhs, true, false)

function _mul_operator!(target, opt, rhs, α, β)
    _check_operator_input(opt, rhs)
    Base.require_one_based_indexing(target)
    expected = _output_size(opt, rhs)
    size(target) == expected || throw(DimensionMismatch(
        "Expected a destination of size $expected; got $(size(target))."))
    S = _cached_sparse(opt)
    S !== nothing && return mul!(target, S, rhs, α, β)
    iszero(β) ? fill!(target, zero(eltype(target))) : (target .*= β)
    iszero(α) && return target
    _add_action!(target, opt, rhs, α)
end

mul!(target::AbstractVector, opt::Union{Operator,MatrixFreeOperator}, rhs::AbstractVector, α::Number, β::Number) =
    _mul_operator!(target, opt, rhs, α, β)
mul!(target::AbstractMatrix, opt::Union{Operator,MatrixFreeOperator}, rhs::AbstractMatrix, α::Number, β::Number) =
    _mul_operator!(target, opt, rhs, α, β)

_output_size(opt, ::AbstractVector) = (size(opt, 1),)
_output_size(opt, rhs::AbstractMatrix) = (size(opt, 1), size(rhs, 2))

_cached_mul(S, rhs::AbstractArray{<:Any,N}, ::Type{T}) where {T,N} =
    convert(Array{T,N}, S * rhs)

export mul
"""
    mul(opt::Operator, rhs)

Multiply an operator by a vector or matrix. The matrix-free implementation
uses Julia threads. For wide blocks on the binary tensor-product basis it can
assign disjoint right-hand-side columns to threads. Otherwise it splits work
over source basis states and sums the partial results.
"""
function mul(opt::Operator, rhs::AbstractVecOrMat)
    _check_operator_input(opt, rhs)
    ctype = promote_type(eltype(opt), eltype(rhs))
    S = _cached_sparse(opt)
    S !== nothing && return _cached_mul(S, rhs, ctype)

    n = size(rhs, 1)
    target = zeros(ctype, _output_size(opt, rhs))
    (isempty(target) || iszero(n) || isempty(opt.M)) && return target

    source, dest = _operator_bases(opt.B)
    representative = _uses_representative(opt, source, dest)
    nt = min(Threads.nthreads(), n)
    if nt == 1
        ws = _operator_workspace(source, dest, representative)
        return _apply_columns!(target, opt, 1:n, rhs, 1, source, dest, ws)
    end

    # Repeat only the cheap bitwise transitions when splitting RHS columns.
    # Use at least two RHS columns per task and avoid launching tasks for tiny blocks.
    if rhs isa AbstractMatrix && _has_tensor_base2_kernel(source, dest)
        width = size(rhs, 2)
        rhs_threads = min(nt, width ÷ 2)
        if rhs_threads > 1 && length(rhs) >= 32_768
            rhs_ranges = dividerange(width, rhs_threads)
            Threads.@threads for i in 1:rhs_threads
                cols = rhs_ranges[i]
                _apply_columns!(view(target, :, cols), opt, 1:n, view(rhs, :, cols),
                                1, source, dest, nothing)
            end
            return target
        end
    end

    ranges = dividerange(n, nt)
    outputs = Vector{typeof(target)}(undef, nt)
    Threads.@threads for i in 1:nt
        out = i == 1 ? target : zeros(ctype, size(target))
        local ws = _operator_workspace(source, dest, representative)
        outputs[i] = _apply_columns!(out, opt, ranges[i], rhs, 1, source, dest, ws)
    end
    for i in 2:nt
        axpy!(one(ctype), outputs[i], target)
    end
    target
end

function *(opt::Union{Operator,MatrixFreeOperator}, rhs::AbstractVecOrMat)
    _check_operator_input(opt, rhs)
    ctype = promote_type(eltype(opt), eltype(rhs))
    S = _cached_sparse(opt)
    S !== nothing && return _cached_mul(S, rhs, ctype)
    target = zeros(ctype, _output_size(opt, rhs))
    _add_action!(target, opt, rhs, true)
end

_cached_sparse(::MatrixFreeOperator) = nothing
_add_action!(y, H::Operator, x, α) = _apply_columns!(y, H, axes(x, 1), x, α)

function _add_action!(y::AbstractVector, A::MatrixFreeOperator, x::AbstractVector, α)
    _add_matrixfree!(y, A.kernel, x, α)
    y
end
function _add_action!(Y::AbstractMatrix, A::MatrixFreeOperator, X::AbstractMatrix, α)
    for (y, x) in zip(eachcol(Y), eachcol(X))
        _add_matrixfree!(y, A.kernel, x, α)
    end
    Y
end

export transition_action
"""
    transition_action(opt::Operator, B::DoubleBasis, rhs::AbstractVecOrMat)
    transition_action(opt::Operator, target::AbstractBasis, source::AbstractBasis, rhs::AbstractVecOrMat)

Apply the local terms stored in `opt` from `source` to `target`. For
a `DoubleBasis`, the target is `B.B1` and the source is `B.B2`.
Each column of a matrix input is treated as a separate state.

The action is `E_target' * H * E_source * rhs`, with `E_source` and
`E_target` the embeddings into the common product basis. The basis stored
in `opt` determines the local site dimensions. Each call uses the supplied
source and target coordinates and visits product states in the source orbits.
"""
transition_action(opt::Operator, B::DoubleBasis, rhs::AbstractVecOrMat{<:Number}) =
    transition_action(opt, B.B1, B.B2, rhs)

function transition_action(opt::Operator, target::AbstractBasis, source::AbstractBasis, rhs::AbstractVecOrMat{<:Number})
    check_doublebasis_compatible(target, source)
    check_doublebasis_compatible(opt.B, source)
    Base.require_one_based_indexing(rhs)
    n = size(source, 1)
    size(rhs, 1) == n || throw(DimensionMismatch("Expected $n source coordinates; got $(size(rhs, 1))."))

    T = promote_type(_term_eltype(opt), eltype(target), eltype(source), eltype(rhs))
    dims = rhs isa AbstractVector ? (size(target, 1),) : (size(target, 1), size(rhs, 2))
    out = zeros(T, dims)
    _apply_columns!(out, opt, axes(rhs, 1), rhs, 1, source, target)
end

#---------------------------------------------------------------------------------------------------
# Operator transitions
#---------------------------------------------------------------------------------------------------
_operator_bases(b::AbstractBasis) = b, b
_operator_bases(b::DoubleBasis) = b.B2, b.B1

@inline _has_tensor_base2_kernel(source, target) =
    source === target && source isa TensorBasis && source.B == 2

# A representative suffices when the operator commutes with each generator
# and both endpoints share the sector. Prove this from the current terms.
_preserves_site_permutations(opt::Operator, b::AbstractBasis) = false
function _preserves_site_permutations(opt::Operator, b::TranslationalBasis)
    L = length(b)
    perm = [mod1(i + b.A, L) for i in 1:L]
    _matches_site_permutations(opt, (perm,))
end
function _commuting_generators(g::AbelianOperator)
    perms, invs = g.perm, g.inv
    for i in eachindex(perms), j in i+1:length(perms)
        _commute_affine(perms[i], invs[i], perms[j], invs[j]) || return false
    end
    true
end
function _preserves_site_permutations(opt::Operator, b::AbelianBasis)
    any(any, b.G.inv) && return false
    # The basis constructor can bypass its commutation check.
    _commuting_generators(b.G) && _matches_site_permutations(opt, b.G.perm)
end

function _matches_site_permutations(opt, permutations)
    _has_jw_parity(opt) && return false
    # Translation sums commonly store one term per site in that site's slot.
    # In that layout the generator can permute the term slots directly.
    all(perm -> _matches_site_ordered_terms(opt, perm), permutations) && return true
    terms = Dict(zip(opt.I, opt.M))
    length(terms) == length(opt) || return false
    translated_sites = Int[]
    for perm in permutations, (sites, M) in zip(opt.I, opt.M)
        resize!(translated_sites, length(sites))
        for k in eachindex(sites)
            translated_sites[k] = perm[sites[k]]
        end
        translated = get(terms, translated_sites, nothing)
        (translated === M || translated == M) || return false
    end
    true
end

function _matches_site_ordered_terms(opt, perm)
    length(opt) == length(perm) || return false
    all(eachindex(perm)) do i
        j = perm[i]
        sites, mapped = opt.I[i], opt.I[j]
        length(sites) == length(mapped) &&
            all(k -> perm[sites[k]] == mapped[k], eachindex(sites)) &&
            (opt.M[i] === opt.M[j] || opt.M[i] == opt.M[j])
    end
end

_uses_representative(opt, source, target) =
    source isa AbstractOnsiteBasis || (source === target && _preserves_site_permutations(opt, source))

_operator_workspace(opt::Operator, source, target) =
    _operator_workspace(source, target, _uses_representative(opt, source, target))

function _operator_workspace(source::AbstractBasis, target::AbstractBasis, representative::Bool)
    _has_tensor_base2_kernel(source, target) && return nothing
    projection = _projection_workspace(target)
    if representative
        dgt = similar(source.dgt)
        lookup = target isa Union{TensorBasis, TranslationalBasis} ? dgt : similar(target.dgt)
        return (dgt, lookup, projection)
    end
    (_orbit_workspace(source), similar(source.dgt), similar(target.dgt), projection)
end

@inline function _tensor_base2_local_index(state::Integer, I::Vector{Int}, L::Integer)
    local_index = 0
    @inbounds for site in I
        local_index = (local_index << 1) | ((state >> (L - site)) & 1)
    end
    local_index + 1
end

@inline function _tensor_base2_replace(state::Integer, I::Vector{Int}, row::Integer, L::Integer)
    row_state = state
    local_row = row - 1
    @inbounds for p = length(I):-1:1
        site = I[p]
        mask = 1 << (L - site)
        if iszero(local_row & 1)
            row_state &= ~mask
        else
            row_state |= mask
        end
        local_row >>= 1
    end
    row_state + 1
end

@inline function _foreach_operator_column(f, opt, source, target, j, ::Nothing)
    state = j - 1
    L = length(source)
    for (M, sites) in zip(opt.M, opt.I)
        _foreach_tensor_transition(f, M, sites, state, L)
    end
    nothing
end

@inline function _foreach_tensor_transition(f, M::SparseMatrixCSC, sites, state, L)
    local_col = _tensor_base2_local_index(state, sites, L)
    rows, vals = rowvals(M), nonzeros(M)
    @inbounds for p in nzrange(M, local_col)
        f(_tensor_base2_replace(state, sites, rows[p], L), vals[p])
    end
end

@inline function _foreach_tensor_transition(f, M::_JWLocalMatrix, sites, state, L)
    left = M.prefix ? 0 : 1 << (L - first(sites))
    right = 1 << (L - last(sites))
    local_col = _jw_endpoint_index(state, left, right)
    endpoint = M.endpoint
    transitions = nzrange(endpoint, local_col)
    isempty(transitions) && return
    parity_mask = 0
    @inbounds for k in (M.prefix ? 1 : 2):(length(sites) - 1)
        parity_mask |= 1 << (L - sites[k])
    end
    _foreach_jw_bit_transition(endpoint, transitions, state, left, right, parity_mask) do _, row, value
        f(row, value)
    end
end

@inline function _foreach_local_transition(f, opt, dgt, base)
    for (M, sites) in zip(opt.M, opt.I)
        _foreach_matrix_transition(f, M, sites, dgt, base)
    end
    nothing
end

@inline function _foreach_matrix_transition(f, M::SparseMatrixCSC, sites, dgt, base)
    local_col = index(dgt, sites; base)
    transitions = nzrange(M, local_col)
    isempty(transitions) && return
    rows, vals = rowvals(M), nonzeros(M)
    @inbounds for p in transitions
        change!(dgt, sites, rows[p]; base)
        f(vals[p])
    end
    change!(dgt, sites, local_col; base)
end

@inline function _foreach_matrix_transition(f, M::_JWLocalMatrix, sites, dgt, base)
    @inbounds begin
        lo, hi = first(sites), last(sites)
        right = dgt[hi]
        left = M.prefix ? zero(right) : dgt[lo]
        endpoint = M.endpoint
        transitions = nzrange(endpoint, Int(2left + right + 1))
        isempty(transitions) && return
        odd = false
        for k in (M.prefix ? 1 : 2):(length(sites) - 1)
            odd = xor(odd, isone(dgt[sites[k]]))
        end
        rows, vals = rowvals(endpoint), nonzeros(endpoint)
        for p in transitions
            bits = rows[p] - 1
            M.prefix || (dgt[lo] = bits >> 1)
            dgt[hi] = bits & 1
            f(odd ? -vals[p] : vals[p])
        end
        M.prefix || (dgt[lo] = left)
        dgt[hi] = right
    end
    nothing
end

@inline _operator_index(b::AbstractBasis, dgt, workspace) = index_nocheck(b, dgt)
@inline _operator_index(b::AbelianBasis, dgt, workspace) = index(b, dgt, workspace)

@inline function _foreach_operator_column(f, opt, source, target, j, ws::Tuple{Any,Any,Any})
    dgt, lookup, projection = ws
    source_norm = change!(source, j, dgt)
    onsite = source isa AbstractOnsiteBasis
    _foreach_local_transition(opt, dgt, source.B) do value
        lookup === dgt || copyto!(lookup, dgt)
        if onsite && !(target isa AbstractOnsiteBasis)
            coeff, row = _projected_amplitude(target, lookup, projection)
        else
            coeff, row = _operator_index(target, lookup, projection)
        end
        iszero(coeff) && return
        scaled = isone(source_norm) ? coeff : coeff / source_norm
        f(row, scaled * value)
    end
end

@inline function _foreach_operator_column(f, opt, source, target, j, ws::Tuple{Any,Any,Any,Any})
    (orbit_dgt, seen), dgt, lookup, projection = ws
    _foreach_orbit(source, j, orbit_dgt, seen) do state, ket
        copyto!(dgt, state)
        _foreach_local_transition(opt, dgt, source.B) do value
            copyto!(lookup, dgt)
            bra, row = _projected_amplitude(target, lookup, projection)
            iszero(bra) || f(row, bra * value * ket)
        end
    end
end

# Digit-buffer entry points used by the scalar TensorBasis benchmark.
function colmn!(target::AbstractVecOrMat, opt::Operator, j::Integer, dgt::AbstractVector,
                coeff=1, scale=1, projection=_projection_workspace(opt.B))
    source, dest = _operator_bases(opt.B)
    ws = if source isa AbstractOnsiteBasis
        (dgt, dest isa TensorBasis ? dgt : similar(dest.dgt), projection)
    else
        _operator_workspace(opt, source, dest)
    end
    _foreach_operator_column(opt, source, dest, j, ws) do row, value
        if target isa AbstractVector
            target[row] += scale * coeff * value
        else
            for k in axes(target, 2)
                target[row, k] += scale * value * coeff[k]
            end
        end
    end
end

function _colmn_row!(target::AbstractMatrix, opt::Operator, j::Integer, dgt::AbstractVector,
                     rhs::AbstractMatrix, row, scale=1, projection=_projection_workspace(opt.B))
    colmn!(target, opt, j, dgt, view(rhs, row, :), scale, projection)
end

#---------------------------------------------------------------------------------------------------
# Spin Matrices
#---------------------------------------------------------------------------------------------------
const PAULI = sparse.(
    [ I(2), [0 1; 1 0], [0 -1im; 1im 0], [1 0; 0 -1] ]
)
const GELLMANN = sparse.([
    I(3),
    [0 1 0; 1 0 0; 0 0 0], 
    [0 -1im 0; 1im 0 0; 0 0 0], 
    [1 0 0; 0 -1 0; 0 0 0], 
    [0 0 1; 0 0 0; 1 0 0], 
    [0 0 -1im; 0 0 0; 1im 0 0], 
    [0 0 0; 0 0 1; 0 1 0],
    [0 0 0; 0 0 -1im; 0 1im 0], 
    [1 0 0; 0 1 0; 0 0 -2] / sqrt(3),
    [1 0 0; 0 1 0; 0 0 1]
])

"""
    σ(i::Integer)
    σ(Is::Integer...)
    σ(Is::Union{<:Tuple, <:AbstractVector})

Return Pauli-basis matrices indexed by integers.

Conventions:
- `σ(0)` is the `2 × 2` identity,
- `σ(1)`, `σ(2)`, `σ(3)` are the usual Pauli `X`, `Y`, `Z` matrices.

When multiple indices are supplied, the result is the Kronecker product in the
same order. This helper is mainly useful for compact low-level construction and
testing; `spin("X")`, `spin("XX")`, and related string interfaces are usually
more convenient for user-facing code.
"""
σ(i::Integer) = PAULI[i+1]
σ(Is::Integer...) = kron((σ(i) for i in Is)...)
σ(Is::Union{<:Tuple, <:AbstractVector}) = σ(Is...)

"""
    λ(i::Integer)
    λ(Is::Integer...)
    λ(Is::Union{<:Tuple, <:AbstractVector})

Return generalized Gell-Mann matrices indexed by integers.

Conventions:
- `λ(0)` is the `3 × 3` identity,
- `λ(1)` through `λ(8)` are the standard traceless Gell-Mann generators.

When several indices are passed, EDKit returns their Kronecker product in order.
This is the qutrit analogue of [`σ`](@ref).
"""
λ(i::Integer) = GELLMANN[i+1]
λ(Is::Integer...) = kron((λ(i) for i in Is)...)
λ(Is::Union{<:Tuple, <:AbstractVector}) = λ(Is...)
#---------------------------------------------------------------------------------------------------
export spin
"""
    spin_coeff(D::Integer)

Return the ladder-operator coefficients for a spin representation of local
dimension `D`.

The returned vector has length `D - 1` and stores the coefficients
`sqrt(i * (D - i))` used to assemble `S+`, `S-`, `Sx`, and `iSy` in EDKit's
local-spin convention. This helper is internal to the `spin_*` constructors but
is documented because it captures the normalization shared by the whole family.
"""
spin_coeff(D::Integer) = [sqrt(i*(D-i)) for i = 1:D-1]

"""
    spin_Sp(D::Integer)

Return the local raising operator `S+` for a `D`-dimensional spin space.

The matrix is sparse and uses the same coefficient convention as
[`spin_coeff`](@ref). For spin-`1/2`, this is the usual two-level raising
operator.
"""
spin_Sp(D::Integer) = sparse(1:D-1, 2:D, spin_coeff(D), D, D)

"""
    spin_Sm(D::Integer)

Return the local lowering operator `S-` for a `D`-dimensional spin space.

This is the Hermitian-adjoint partner of [`spin_Sp`](@ref) in EDKit's local
spin convention.
"""
spin_Sm(D::Integer) = sparse(2:D, 1:D-1, spin_coeff(D), D, D)

"""
    spin_Sx(D::Integer)

Return the local `Sx` operator for a `D`-dimensional spin space.

EDKit assembles this as `(S+ + S-) / 2`, using the coefficient convention from
[`spin_coeff`](@ref).
"""
function spin_Sx(D::Integer)
    coeff = spin_coeff(D) / 2
    sp = sparse(1:D-1, 2:D, coeff, D, D)
    sp + sp'
end

"""
    spin_iSy(D::Integer)

Return the antisymmetric matrix corresponding to `i Sy` for a local spin space
of dimension `D`.

This is intentionally `i Sy` rather than `Sy` itself, so that lowercase `"y"`
spin strings can remain real-valued in EDKit's many-body construction
convention. The final complex phase, when needed, is restored by [`spin`](@ref)
through `spin_ny`.
"""
function spin_iSy(D::Integer)
    coeff = spin_coeff(D) / 2
    sp = sparse(1:D-1, 2:D, coeff, D, D)
    sp - sp'
end

"""
    spin_Sz(D::Integer)

Return the diagonal `Sz` operator for a `D`-dimensional spin space.

The diagonal entries run from `J` down to `-J` with `J = (D - 1) / 2`, matching
the standard spin-`J` representation.
"""
function spin_Sz(D::Integer)
    J = (D-1) / 2
    sparse(1:D, 1:D, J:-1:-J)
end
#---------------------------------------------------------------------------------------------------
"""
    spin_dict(c::Char, D::Integer)

Translate one character from EDKit's spin-string syntax into a local sparse
operator matrix.

Supported symbols include:
- lowercase `"x"`, `"y"`, `"z"`, `"+"`, `"-"` for generic spin representations,
- `"1"` or `"I"` for the local identity,
- uppercase `"X"`, `"Y"`, `"Z"` for Pauli-style spin-`1/2` operators only.

This is an internal parser used by [`spin_product`](@ref). It throws when a
symbol is invalid for the requested local dimension.
"""
function spin_dict(c::Char, D::Integer)
    isequal(c, '+') && return spin_Sp(D)
    isequal(c, '-') && return spin_Sm(D)
    isequal(c, 'x') && return spin_Sx(D)
    isequal(c, 'y') && return spin_iSy(D)
    isequal(c, 'z') && return spin_Sz(D)
    isequal(c, '1') && return spdiagm(ones(D))
    isequal(c, 'I') && return spdiagm(ones(D))

    @assert isequal(D, 2) "Invalid spin symbol: $c."
    isequal(c, 'X') && return sparse([0 1; 1  0])
    isequal(c, 'Y') && return sparse([0 1;-1  0])
    isequal(c, 'Z') && return sparse([1 0; 0 -1])
    error("Invalid spin symbol: $c.")
end
#---------------------------------------------------------------------------------------------------
"""
    spin_ny(s::AbstractString, D::Integer)

Count how many `y`-type factors appear in the symbolic spin string `s`.

For `D = 2`, both lowercase `"y"` and uppercase `"Y"` count. For higher local
dimension only lowercase `"y"` is meaningful. This count is used by
[`spin`](@ref) to restore the correct phase relating the real-valued internal
`i Sy` convention to the requested physical operator.
"""
@inline function spin_ny(s::AbstractString, D::Integer)
    n = 0
    if isequal(D, 2)
        for c in s
            n += isequal(c, 'y') || isequal(c, 'Y')
        end
    else
        for c in s
            n += isequal(c, 'y')
        end
    end
    n
end

"""
    spin_product(s::AbstractString, D::Integer)

Form the raw Kronecker product associated with the symbolic spin string `s`.

Each character is converted by [`spin_dict`](@ref), then combined left-to-right
with `kron`. The result does not yet include the phase correction associated
with repeated `y` factors; [`spin`](@ref) applies that correction afterwards and
caches the final matrix.
"""
function spin_product(s::AbstractString, D::Integer)
    isempty(s) && error("Empty spin string.")
    mat = spin_dict(first(s), D)
    for c in Iterators.drop(s, 1)
        mat = kron(mat, spin_dict(c, D))
    end
    mat
end

const SPIN_CACHE = LRU{Tuple{Int, String},
    Union{SparseMatrixCSC{Float64, Int}, SparseMatrixCSC{ComplexF64, Int}}}(maxsize=256)
#---------------------------------------------------------------------------------------------------
"""
    spin(s::String; D::Integer=2)

Return the local operator encoded by the string `s`.

For `D = 2`, uppercase Pauli-style labels such as `"X"`, `"Y"`, `"Z"` are
supported, as well as lowercase spin-operator labels such as `"x"`, `"y"`,
`"z"`, `"+"`, `"-"`, and `"1"`. Multi-site strings like `"xx"` or `"x1z"`
build Kronecker products in the given order.

**Case convention** (D = 2):
- Uppercase `"X"`, `"Y"`, `"Z"` are the Pauli matrices, e.g. `spin("X") = [0 1; 1 0]`.
- Lowercase `"x"`, `"y"`, `"z"` are the spin-1/2 operators, e.g. `spin("x") = [0 1/2; 1/2 0]`.
  Equivalently, `spin("X") == 2 * spin("x")`.

For higher local dimension `D > 2` only the lowercase spin-operator labels are
meaningful (uppercase Pauli-style labels are rejected with an error).

Returns:
- A sparse matrix acting on `length(s)` sites, with real entries for strings
  containing an even number of `y` or `Y` factors.
"""
function spin(s::String; D::Integer=2)
    key = (Int(D), s)
    mat = get!(SPIN_CACHE, key) do
        ny = spin_ny(s, D)
        raw = spin_product(s, D)
        if iseven(ny)
            (-1.0)^(ny ÷ 2) * raw
        else
            (-1.0im)^ny * raw
        end
    end
    copy(mat)
end
spin(c::Number, s::String; D::Integer=2) = c * spin(s, D=D)
#---------------------------------------------------------------------------------------------------
"""
    spin(spins::Tuple{<:Number, String}...; D::Integer=2)

Build a linear combination of local operators.

Each argument should be a pair `(coefficient, "operator_string")`, for example
`spin((1.0, "xx"), (1.0, "yy"), (0.5, "zz"))`.

Returns:
- The sparse linear combination of all requested local operator strings.
"""
function spin(spins::Tuple{<:Number, String}...; D::Integer=2)
    sum(ci * spin(si, D=D) for (ci, si) in spins)
end

spin(spins::AbstractVector{<:Tuple{<:Number, String}}; D::Integer=2) = spin(spins..., D=D)
#---------------------------------------------------------------------------------------------------
"""
    operator(s::String, inds, basis)

Convenience wrapper around [`spin`](@ref) and [`operator`](@ref) that builds a
local operator matrix from a symbolic string before embedding it in the many-body
basis.
"""
function operator(s::String, inds::AbstractVector{<:Integer}, basis::AbstractBasis)
    mat = spin(s, D=basis.B)
    operator(mat, inds, basis)
end
#---------------------------------------------------------------------------------------------------
"""
    operator(s::String, inds, L; base=2)

Construct an [`Operator`](@ref) from a symbolic local operator string acting on
the full tensor-product basis of a length-`L` system.
"""
function operator(s::String, inds::AbstractVector{<:Integer}, L::Integer; base::Integer=2)
    basis = TensorBasis(L=L, base=base)
    operator(s, inds, basis)
end
#---------------------------------------------------------------------------------------------------
"""
    trans_inv_operator(s::String, inds, basis)

Convenience wrapper around [`spin`](@ref) and [`trans_inv_operator`](@ref) for
translation-invariant symbolic local terms.
"""
function trans_inv_operator(s::String, inds::AbstractVector{<:Integer}, basis::AbstractBasis)
    mat = spin(s, D=basis.B)
    trans_inv_operator(mat, inds, basis)
end
#---------------------------------------------------------------------------------------------------
"""
    trans_inv_operator(s::String, basis)

Construct a translation-invariant many-body operator from a symbolic local
operator string whose support size is inferred from `length(s)`.
"""
function trans_inv_operator(s::String, basis::AbstractBasis)
    mat = spin(s, D=basis.B)
    trans_inv_operator(mat, length(s), basis)
end
#---------------------------------------------------------------------------------------------------
"""
    trans_inv_operator(s::String, L; base=2)

Construct a translation-invariant symbolic operator on the full tensor-product
basis of a length-`L` system.
"""
function trans_inv_operator(s::String, L::Integer; base::Integer=2)
    basis = TensorBasis(L=L, base=base)
    trans_inv_operator(s, basis)
end
