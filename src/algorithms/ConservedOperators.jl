export conserved_operators, eigenstate_operators

# Embed complex vectors into a real vector space when coefficients are real.
function _search_columns(xs, real_coefficients, scale=1;
                         embed=real_coefficients && any(x -> !(eltype(x) <: Real), xs))
    T = promote_type(typeof(scale), (eltype(x) for x in xs)...)
    m = length(first(xs))
    A = Matrix{real_coefficients ? real(T) : T}(undef, embed ? 2m : m, length(xs))
    _fill_search_columns!(A, xs, scale, real_coefficients, embed)
end

function _fill_search_columns!(A, xs, scale, real_coefficients, embed)
    m = length(first(xs))
    for (j, x) in enumerate(xs)
        if real_coefficients
            @views A[1:m, j] .= scale .* real.(vec(x))
            if embed
                @views A[m+1:2m, j] .= scale .* imag.(vec(x))
            end
        else
            @views A[:, j] .= scale .* vec(x)
        end
    end
    A
end

# Remove a common diagonal offset without making any diagonal entry larger.
function _shift_search_operator(o::AbstractMatrix)
    d = diag(o)
    lo, hi = extrema(real, d)
    shift = clamp(zero(lo), lo, hi)
    if !(eltype(o) <: Real)
        lo, hi = extrema(imag, d)
        shift = complex(shift, clamp(zero(lo), lo, hi))
    end
    iszero(shift) ? o : o - shift * I
end

_shift_search_operator(o::_JWLocalMatrix) = o

function _shift_search_operator(o::Operator)
    o.B isa DoubleBasis && return o
    # A local identity embeds as a global identity in this basis.
    mats = map(_shift_search_operator, o.M)
    all(i -> mats[i] === o.M[i], eachindex(mats)) && return o
    operator(mats, o.I, o.B)
end

_shift_search_operator(o) = o
_dense_search_matrix(o::Matrix) = o
_dense_search_matrix(o) = Matrix(o)

function _search_options(coefficients, metric, rtol)
    coefficients in (:real, :complex) || throw(ArgumentError("coefficients must be :real or :complex"))
    metric in (:operator, :coefficients) || throw(ArgumentError("metric must be :operator or :coefficients"))
    isfinite(rtol) && 0 <= rtol < 1 || throw(ArgumentError("rtol must be finite and satisfy 0 <= rtol < 1"))
end

function _check_search_bases(inputs)
    ops = [x for x in inputs if x isa Operator]
    for o in ops
        o.B isa DoubleBasis && throw(ArgumentError("DoubleBasis operators require an explicit matrix with a common domain and codomain"))
    end
    isempty(ops) && return
    all(o -> _same_operator_basis(ops[1].B, o.B), ops) ||
        throw(ArgumentError("EDKit operators must use the same basis; reuse the basis object for symmetry bases"))
end

# B is the chosen metric map, R the residual map, and E contains metric-space
# vectors to exclude. All columns are already represented over the selected
# real or complex coefficient field.
function _solve_operator_search(B, R, E; rtol, metric_rows=size(B, 1), exclusion_norms=nothing)
    n = size(B, 2)
    scales = [norm(view(B, :, i)) for i in 1:n]
    nz = findall(!iszero, scales)
    isempty(nz) && throw(ArgumentError("all candidate directions have zero norm in the chosen metric"))
    Bs = B[:, nz] * Diagonal(1 ./ scales[nz])
    f = svd(Bs; full=size(Bs, 1) < size(Bs, 2))
    rank = count(x -> x > rtol * first(f.S), f.S)
    rank > 0 || throw(ArgumentError("no candidate directions remain after rank truncation"))
    W = zeros(eltype(f.V), n, rank)
    W[nz, :] = Diagonal(1 ./ scales[nz]) * f.V[:, 1:rank] * Diagonal(1 ./ f.S[1:rank])

    discarded = zeros(eltype(W), n, n - rank)
    for (k, i) in enumerate(findall(iszero, scales))
        discarded[i, k] = 1
    end
    offset = n - length(nz)
    if rank < length(nz)
        discarded[nz, offset+1:end] = Diagonal(1 ./ scales[nz]) * f.V[:, rank+1:end]
    end

    excluded_rank = 0
    if size(E, 2) > 0
        # Normalize constraints before rank detection, without changing their null space.
        F = E' * B * W
        rownorms = [norm(view(F, i, :)) for i in axes(F, 1)]
        # Treat roundoff-level projection of an orthogonal exclusion as zero.
        enorms = isnothing(exclusion_norms) ? [norm(col) for col in eachcol(E)] : exclusion_norms
        nonzero = [i for i in eachindex(rownorms) if rownorms[i] > max(rtol, eps(Float64) * 10) * enorms[i]]
        if !isempty(nonzero)
            F = Diagonal(1 ./ rownorms[nonzero]) * F[nonzero, :]
            ef = svd(F; full=size(F, 1) < size(F, 2))
            excluded_rank = count(x -> x > rtol * first(ef.S), ef.S)
            excluded_rank < rank || throw(ArgumentError("exclusions remove the entire candidate space"))
            W = W * ef.V[:, excluded_rank+1:end]
        end
    end
    result = _search_results(R, W * _search_directions(R * W))
    # Packing can remove more zero rows than a thin SVD would omit.
    missing = min(metric_rows, length(nz)) - length(f.S)
    singular_values = missing > 0 ? [f.S; zeros(eltype(f.S), missing)] : f.S
    (; result..., rank, discarded,
       singular_values, rank_tolerance=rtol, excluded_rank)
end

_search_directions(R) = svd(R; full=size(R, 1) < size(R, 2)).V

_search_residuals(R, vectors) = [norm(R * v) for v in eachcol(vectors)]

function _search_results(R, vectors)
    # Measure the directions actually returned, after mapping them back to the
    # original coefficients. Cancellation can make the SVD values differ.
    residuals = _search_residuals(R, vectors)
    order = sortperm(residuals)
    (; values=residuals[order].^2, vectors=vectors[:, order], residuals=residuals[order])
end

# A Euclidean coefficient metric already has full rank and needs no whitening.
function _coefficient_search(R; rtol)
    rank = size(R, 2)
    result = _search_results(R, _search_directions(R))
    discarded = Matrix{eltype(result.vectors)}(undef, rank, 0)
    singular_values = ones(eltype(result.values), rank)
    overlap = Hermitian(Diagonal(ones(eltype(result.vectors), rank)))
    sol = (; result..., rank, discarded, singular_values,
           rank_tolerance=rtol, excluded_rank=0)
    return sol, overlap
end

_sparse_search_input(o) = o isa Operator || (o isa AbstractMatrix && issparse(o))
function _sparse_search_matrix(o::SparseMatrixCSC; real_support=false)
    # Densely populated CSC inputs can share a dense copy. When only real
    # overlaps are used, the imaginary entries need no rows in the metric map.
    limit = length(o) ÷ 2
    support = real_support ? v -> !iszero(real(v)) : !iszero
    nnz(o) > limit && count(support, _search_entries(o)) > limit ? Matrix(o) : o
end
_sparse_search_matrix(o; real_support=false) = _sparse_search_matrix(sparse(o); real_support)

_search_entries(o::AbstractMatrix) = o
_search_entries(o::SparseMatrixCSC) = view(nonzeros(o), 1:nnz(o))

function _scaled_exclusion_norm(entries, scale)
    # Scale entries before taking the norm so the unscaled norm can overflow
    # even when the normalized Hilbert–Schmidt norm is representable.
    isempty(entries) ? zero(scale) : norm(scale * entry for entry in entries)
end

function _search_exclusion_norms(excluded, scale, real_support)
    # With real candidate columns, imaginary entries contribute to the
    # exclusion norm even though they cannot contribute to the overlap.
    real_support && any(o -> !(eltype(o) <: Real), excluded) || return nothing
    [_scaled_exclusion_norm(_search_entries(o), scale) for o in excluded]
end

# Dense BLAS is preferable once the CSC products or support become large.
_sparse_search_product(o) = o isa SparseMatrixCSC && nnz(o) <= length(o) ÷ 4

function _search_commutators(h, shifted, ::Type{T}) where T
    M = _sparse_search_product(h) && all(_sparse_search_product, shifted) ? SparseMatrixCSC{T, Int} : Matrix{T}
    H = convert(M, h)
    map(shifted) do o
        Q = convert(M, o)
        H * Q - Q * H
    end
end

# Store only coordinates shared by at least one column. Zero rows carry no
# information for the SVD, but the full Hilbert-space dimension fixes scale.
function _packed_search_columns(xs, real_coefficients, scale;
                                embed=real_coefficients && any(x -> !(eltype(x) <: Real), xs))
    all(x -> x isa SparseMatrixCSC, xs) || return _search_columns(xs, real_coefficients, scale; embed)
    max_support = length(first(xs)) ÷ 2
    real_support = real_coefficients && !embed
    support = Dict{Int,Int}()
    for x in xs
        _collect_search_support!(support, x, max_support, real_support) ||
            return _search_columns(xs, real_coefficients, scale; embed)
    end
    T = promote_type(typeof(scale), (eltype(x) for x in xs)...)
    m = length(support)
    A = zeros(real_coefficients ? real(T) : T, embed ? 2m : m, length(xs))
    for (col, x) in enumerate(xs)
        _fill_packed_search_column!(A, col, x, support, scale, real_coefficients, embed)
    end
    A
end

# Specialize the coordinate loops on each CSC's value and index types.
function _collect_search_support!(support, x::SparseMatrixCSC, max_support, real_support)
    if nnz(x) > max_support && count(v -> !iszero(real_support ? real(v) : v), _search_entries(x)) > max_support
        return false
    end
    rows, values = rowvals(x), nonzeros(x)
    for j in axes(x, 2), p in nzrange(x, j)
        value = real_support ? real(values[p]) : values[p]
        iszero(value) && continue
        k = rows[p] + (j - 1) * size(x, 1)
        get!(support, k, length(support) + 1)
        length(support) > max_support && return false
    end
    true
end

function _fill_packed_search_column!(A, col, x::SparseMatrixCSC, support, scale, real_coefficients, embed)
    real_support = real_coefficients && !embed
    m = length(support)
    rows, values = rowvals(x), nonzeros(x)
    for j in axes(x, 2), p in nzrange(x, j)
        value = real_support ? real(values[p]) : values[p]
        iszero(value) && continue
        i = support[rows[p] + (j - 1) * size(x, 1)]
        A[i, col] = scale * (real_coefficients ? real(value) : value)
        if embed
            A[m + i, col] = scale * imag(value)
        end
    end
    nothing
end

_search_local_matrix(o) = o
_search_local_matrix(o::_JWLocalMatrix) = o.endpoint
_search_hermitian_terms(o) = all(t -> ishermitian(_search_local_matrix(t)), o.M)

function _search_ishermitian(o, matrix, ::Type{T}) where T
    ishermitian(matrix) && return true
    # Hermitian terms remain Hermitian under projection, even when their
    # projected values cancel down to the numerical precision of the basis.
    if o isa Operator && o.B isa AbstractPermuteBasis && _search_hermitian_terms(o)
        return true
    end
    # A real scalar offset cannot make a non-Hermitian matrix Hermitian.
    # Keep the imaginary diagonal in the check.
    lo, hi = extrema(real, diag(matrix))
    shift = clamp(zero(lo), lo, hi)
    centered = iszero(shift) ? matrix : matrix - shift * I
    M = convert(matrix isa SparseMatrixCSC ? SparseMatrixCSC{T, Int} : Matrix{T}, centered)
    isapprox(M, M'; rtol=1e-10, atol=0)
end

"""
    conserved_operators(H, candidates; coefficients=:real, metric=:operator,
                        exclude=[], rtol=1e-10)

Find combinations `Q = sum(c[a] * candidates[a])` minimizing the squared
Hilbert–Schmidt norm of `[H,Q]` divided by the chosen norm of `Q`. Inputs may
be matrices or EDKit `Operator`s acting in the same nonempty basis. For
sparse problems, the search only stores matrix coordinates in the support
of the candidates, commutators, or exclusions. Dense or mixed inputs can
use dense matrix products and search columns.

`metric=:operator` (default) normalizes the Hilbert–Schmidt norm of `Q`;
`:coefficients` uses the Euclidean norm of `c`, which depends on candidate
scaling and may admit zero physical operators. `exclude` is a vector of
operators to which the result must be orthogonal under the Hilbert–Schmidt
inner product (its real part for `coefficients=:real`). The tolerance for
negligible overlap uses the full norm of each exclusion. `exclude` requires
`metric=:operator`. `coefficients=:real` requires Hermitian candidates;
`:complex` permits general candidates. `rtol` is a relative threshold on
singular values after candidate normalization. With `metric=:operator`,
the search rechecks an EDKit direction when its whole projected matrix is
at the scale of projection roundoff. On built-in permutation orbits it
averages ordinary local diagonal terms from their exact stored values.
Supported pure spin rotations also recheck ambiguous off-diagonal
contributions using their exact phases. Other cases use ordinary
projection. The recheck starts from the local coefficients stored by
`Operator`.

Returns a named tuple containing `values`, coefficient columns `vectors`,
`commutator` and `overlap` Gram matrices, `residuals`, retained `rank`,
`discarded` coefficient directions, `singular_values`, `rank_tolerance`, and
`excluded_rank`. `overlap` is the chosen metric and `values` are the squared
residuals of the returned coefficient columns. Each Gram matrix uses the
normalized trace `tr / D`.
For `metric=:coefficients`, the overlap is the identity instead.

A projected or symmetry-reduced basis measures conservation within that
subspace, not necessarily in the full Hilbert space. Matrix inputs carry no
basis information, so the caller must ensure their coordinates agree.
"""
function conserved_operators(H, candidates::AbstractVector; coefficients::Symbol=:real,
                             metric::Symbol=:operator, exclude::AbstractVector=[], rtol::Real=1e-10)
    _search_options(coefficients, metric, rtol)
    isempty(candidates) && throw(ArgumentError("at least one candidate is required"))
    !isempty(exclude) && metric !== :operator && throw(ArgumentError("exclude requires metric=:operator"))
    _check_search_bases(vcat(Any[H], candidates, exclude))
    d = size(H, 1)
    d > 0 && size(H, 2) == d || throw(ArgumentError("H must be a nonempty square matrix"))
    all(o -> size(o) == (d, d), [candidates; exclude]) || throw(DimensionMismatch("all operators must have the same dimensions as H"))
    T = promote_type(Float64, eltype(H), (eltype(o) for o in candidates)...)
    sparse_inputs = _sparse_search_input(H) && all(_sparse_search_input, candidates) && all(_sparse_search_input, exclude)
    function prepare(o; real_support=false)
        raw = sparse_inputs ? _sparse_search_matrix(o; real_support) : _dense_search_matrix(o)
        metric === :coefficients && return raw, false
        refined = _search_projected_matrix(o, raw)
        refined === raw && return raw, false
        matrix = sparse_inputs ? _sparse_search_matrix(refined; real_support) : _dense_search_matrix(refined)
        matrix, true
    end
    materialize(o; real_support=false) = first(prepare(o; real_support))
    search_columns = sparse_inputs ? _packed_search_columns : _search_columns
    shifted_H = _shift_search_operator(H)
    h = materialize(shifted_H)
    if metric === :operator && H isa Operator && H.B isa _SearchOrbitBasis &&
            shifted_H !== H && _search_near_scalar(h, _search_projection_relative_error(H, h))
        # A local shift can expose a projected scalar that had canceled
        # exactly. Refine the original sum before subtracting that offset.
        original, refined = prepare(H)
        refined && (h = _shift_search_operator(original))
    end
    prepared = prepare.(candidates)
    ops = first.(prepared)
    real_coefficients = coefficients === :real
    if real_coefficients
        all(_search_ishermitian(o, matrix, T) for (o, matrix) in zip(candidates, ops)) ||
            throw(ArgumentError("real coefficients require Hermitian candidates"))
    end
    shifted = map(candidates, prepared) do candidate, (matrix, refined)
        # A refined direction can be small because its local contributions
        # cancel. Keep that resolution when removing its scalar offset.
        refined && return _shift_search_operator(matrix)
        o = _shift_search_operator(candidate)
        o === candidate ? matrix : materialize(o)
    end
    commutators = _search_commutators(h, shifted, T)
    scale = inv(sqrt(d))
    R = search_columns(commutators, real_coefficients, scale)
    if metric === :coefficients
        sol, overlap = _coefficient_search(R; rtol)
    else
        embed = real_coefficients && any(o -> !(eltype(o) <: Real), ops)
        real_support = real_coefficients && !embed
        exclusion_norms = nothing
        if isempty(exclude)
            B = search_columns(ops, real_coefficients, scale; embed)
            E = zeros(eltype(B), size(B, 1), 0)
        else
            excluded = [materialize(o; real_support) for o in exclude]
            exclusion_norms = _search_exclusion_norms(excluded, scale, real_support)
            # Pack the candidate and exclusion overlaps in the same coordinates.
            BE = search_columns(vcat(ops, excluded), real_coefficients, scale; embed)
            B = view(BE, :, 1:length(ops))
            E = view(BE, :, length(ops)+1:size(BE, 2))
        end
        sol = _solve_operator_search(B, R, E; rtol, metric_rows=(embed ? 2 : 1) * d^2, exclusion_norms)
        overlap = Hermitian(B' * B)
    end
    (; sol..., commutator=Hermitian(R' * R), overlap)
end

function _normalized_search_states(states)
    V = states isa AbstractVector ? reshape(states, :, 1) : states
    d, m = size(V)
    d > 0 && m > 0 || throw(ArgumentError("states must be nonempty"))
    P = Matrix{promote_type(Float64, eltype(V))}(V)
    for column in eachcol(P)
        n = norm(column)
        isfinite(n) && n > 0 || throw(ArgumentError("states must have finite, nonzero norms"))
        column ./= n
    end
    P
end

function _state_search_residuals(candidates, P, weights, objective; real_means=false)
    root_weights = sqrt.(weights)
    map(candidates) do o
        # Subtract scalar shifts before multiplying so large diagonal offsets
        # cannot obscure the part of the action perpendicular to the states.
        action = _shift_search_operator(o) * P
        means = [dot(p, a) for (p, a) in zip(eachcol(P), eachcol(action))]
        real_means && (means = real.(means))
        objective === :mixture && fill!(means, sum(weights .* means))
        for (j, column) in enumerate(eachcol(action))
            @views column .= root_weights[j] .* (column .- means[j] .* P[:, j])
        end
        action
    end
end

"""
    eigenstate_operators(candidates, states; objective=:each_state,
                         metric=:coefficients, coefficients=:real, weights=nothing,
                         exclude=[], rtol=1e-10)

Find candidate operators for which the supplied state vector, or columns of a
state matrix, have small variance. States are normalized individually and
nonnegative `weights` are normalized to sum to one. `objective=:each_state`
minimizes the weighted average of individual variances, allowing different
eigenvalues for different states. `objective=:mixture` uses the variance in
the corresponding mixed state and therefore requires a common eigenvalue for
zero variance. [`covmat`](@ref) and [`qimsolve`](@ref) use the density matrix
formed from the supplied amplitudes.

The default `metric=:coefficients` avoids materializing operator matrices but
depends on candidate scaling and can admit combinations representing the zero
operator. `metric=:operator` uses the normalized Hilbert–Schmidt norm and
removes dependent physical operators, but materializes dense matrices.
`exclude` requires `metric=:operator` and uses the Hilbert–Schmidt convention
of [`conserved_operators`](@ref). Real coefficients do not by themselves
ensure Hermiticity: supply Hermitian candidates when a Hamiltonian is desired.

Returns the same diagnostics as [`conserved_operators`](@ref), except that the
objective Gram matrix is named `covariance` rather than `commutator`. The
search acts in the basis represented by the inputs; projected or symmetry
bases yield only an in-subspace statement.
"""
function eigenstate_operators(candidates::AbstractVector, states::AbstractVecOrMat;
        objective::Symbol=:each_state, metric::Symbol=:coefficients, coefficients::Symbol=:real,
        weights=nothing, exclude::AbstractVector=[], rtol::Real=1e-10)
    _search_options(coefficients, metric, rtol)
    objective in (:each_state, :mixture) || throw(ArgumentError("objective must be :each_state or :mixture"))
    isempty(candidates) && throw(ArgumentError("at least one candidate is required"))
    !isempty(exclude) && metric !== :operator && throw(ArgumentError("exclude requires metric=:operator"))
    _check_search_bases([candidates; exclude])
    P = _normalized_search_states(states)
    d, m = size(P)
    all(o -> size(o) == (d, d), [candidates; exclude]) || throw(DimensionMismatch("operators and states must have matching dimensions"))
    w = if isnothing(weights)
        fill(1 / m, m)
    else
        supplied = collect(weights)
        length(supplied) == m && all(x -> x isa Real && isfinite(x) && x >= 0, supplied) ||
            throw(ArgumentError("weights must be nonnegative, finite, and match the states"))
        largest = maximum(supplied)
        largest > 0 || throw(ArgumentError("at least one weight must be positive"))
        scaled = map(supplied) do weight
            value, maximum_value, _ = promote(weight, largest, 1.0)
            value / maximum_value
        end
        scaled ./ sum(scaled)
    end
    residuals = _state_search_residuals(candidates, P, w, objective)
    real_coefficients = coefficients === :real
    R = _search_columns(residuals, real_coefficients)
    if metric === :coefficients
        sol, overlap = _coefficient_search(R; rtol)
    else
        scale = inv(sqrt(d))
        B = _search_columns(_dense_search_matrix.(candidates), real_coefficients, scale)
        excluded = _dense_search_matrix.(exclude)
        embed = real_coefficients && size(B, 1) > d^2
        E = isempty(excluded) ? zeros(eltype(B), size(B, 1), 0) :
            _search_columns(excluded, real_coefficients, scale; embed)
        exclusion_norms = _search_exclusion_norms(excluded, scale, real_coefficients && !embed)
        sol = _solve_operator_search(B, R, E; rtol, exclusion_norms)
        overlap = Hermitian(B' * B)
    end
    (; sol..., covariance=Hermitian(R' * R), overlap)
end
