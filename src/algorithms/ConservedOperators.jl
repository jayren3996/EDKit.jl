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
function _solve_operator_search(B, R, E; rtol)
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
        enorms = [norm(view(E, :, i)) for i in axes(E, 2)]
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
    (; result..., rank, discarded,
       singular_values=f.S, rank_tolerance=rtol, excluded_rank)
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

"""
    conserved_operators(H, candidates; coefficients=:real, metric=:operator,
                        exclude=[], rtol=1e-10)

Find combinations `Q = sum(c[a] * candidates[a])` minimizing the squared
Hilbert–Schmidt norm of `[H,Q]` divided by the chosen norm of `Q`. Inputs may
be matrices or EDKit `Operator`s acting in the same nonempty basis. Operators
are converted to dense matrices; this is intended for small systems.

`metric=:operator` (default) normalizes the Hilbert–Schmidt norm of `Q`;
`:coefficients` uses the Euclidean norm of `c`, which depends on candidate
scaling and may admit zero physical operators. `exclude` is a vector of
operators to which the result must be Hilbert–Schmidt orthogonal; it requires
`metric=:operator`. `coefficients=:real` requires Hermitian candidates;
`:complex` permits general candidates. `rtol` is a relative threshold on
singular values after candidate normalization.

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
    h = convert(Matrix{T}, _dense_search_matrix(_shift_search_operator(H)))
    ops = _dense_search_matrix.(candidates)
    if coefficients === :real
        all(ops) do matrix
            o = convert(Matrix{T}, matrix)
            isapprox(o, o'; rtol=1e-10, atol=0)
        end || throw(ArgumentError("real coefficients require Hermitian candidates"))
    end
    real_coefficients = coefficients === :real
    commutators = map(candidates) do candidate
        o = convert(Matrix{T}, _dense_search_matrix(_shift_search_operator(candidate)))
        h * o - o * h
    end
    scale = inv(sqrt(d))
    R = _search_columns(commutators, real_coefficients, scale)
    if metric === :coefficients
        sol, overlap = _coefficient_search(R; rtol)
    else
        B = _search_columns(ops, real_coefficients, scale)
        E = _search_exclusions(exclude, B, real_coefficients, scale)
        sol = _solve_operator_search(B, R, E; rtol)
        overlap = Hermitian(B' * B)
    end
    (; sol..., commutator=Hermitian(R' * R), overlap)
end

function _search_exclusions(exclude, B, real_coefficients, scale)
    isempty(exclude) && return zeros(eltype(B), size(B, 1), 0)
    excluded = _dense_search_matrix.(exclude)
    # Match the embedding of B. An imaginary component perpendicular to a
    # purely real candidate space cannot constrain its coefficients.
    embed = real_coefficients && size(B, 1) > length(first(excluded))
    _search_columns(excluded, real_coefficients, scale; embed)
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
`exclude` requires `metric=:operator`. Real coefficients do not by themselves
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
        E = _search_exclusions(exclude, B, real_coefficients, scale)
        sol = _solve_operator_search(B, R, E; rtol)
        overlap = Hermitian(B' * B)
    end
    (; sol..., covariance=Hermitian(R' * R), overlap)
end
