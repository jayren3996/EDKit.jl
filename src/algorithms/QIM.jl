#---------------------------------------------------------------------------------------------------
# Quantum Inverse Method
# Calculate Hamiltonian from eigen state(s).
#---------------------------------------------------------------------------------------------------
export covmat
"""
covmat(ol::AbstractVector, v::AbstractVecOrMat{<:Number})

Return the covariant matrix for a given list of operators:
    Cᵢⱼ = 1/2⟨v|{hᵢ,hⱼ}|v⟩ - ⟨v|hᵢ|v⟩⟨v|hⱼ|v⟩,
or for a set of vector,
    Cᵢⱼ = 1/2Tr[ρ{hᵢ,hⱼ}] - Tr[ρhᵢ]Tr[ρhⱼ],
where ρ = 1/N∑ₙ|vₙ⟩⟨vₙ|.

Arguments:
- `ol`: List of operators, represented by matrices or `Operator`s.
- `v`: Target state represented by a vector, or target states represented by
  matrix columns. Use unit-norm states for an equally weighted density matrix.

Returns:
- cm: (Symmetric real) matrix.

Note:
- The anticommutator formula assumes Hermitian operators. For a normalized
  density matrix, the implementation uses a real Gram matrix of centered
  operator actions.
"""
function covmat(ol::AbstractVector, v::AbstractVecOrMat{<:Number})
    R, means = _qim_problem(ol, v)
    _qim_covariance(R, means)
end
#---------------------------------------------------------------------------------------------------
export qimsolve
"""
    qimsolve(ol, v; tol=1e-7)

Solve the quantum inverse method problem for a list of operators `ol` and
target state data `v` by finding the small-variance directions of the
covariance matrix.

Returns orthonormal coefficient columns whose measured variance is at most
`tol`. The target states have the same interpretation as in [`covmat`](@ref).
"""
function qimsolve(ol::AbstractVector, v::AbstractVecOrMat{<:Number}; tol::Real=1e-7)
    R, means = _qim_problem(ol, v)
    isempty(ol) && return R
    if !isnothing(means)
        # The covariance formula for unnormalized data can be indefinite.
        result = eigen(_qim_covariance(R, means))
        return result.vectors[:, result.values .<= tol]
    end
    result = _search_results(R, _search_directions(R))
    result.vectors[:, result.values .<= tol]
end

function _qim_problem(ol, v)
    isempty(ol) && return zeros(0, 0), nothing
    V = v isa AbstractVector ? reshape(v, :, 1) : v
    P = Matrix{promote_type(Float64, eltype(V))}(V)
    m = size(V, 2)
    n = norm(P)
    target = sqrt(m)
    # The formula uses the supplied amplitudes, so unequal column norms
    # contribute in proportion to their squares.
    if m > 0 && isapprox(n, target; rtol=4eps(real(float(eltype(V)))))
        P .*= target / n
        residuals = _state_search_residuals(ol, P, fill(1 / m, m), :mixture; real_means=true)
        return convert(Matrix{Float64}, _search_columns(residuals, true)), nothing
    end
    actions = [o * P for o in ol]
    means = [real(dot(P, a)) / m for a in actions]
    R = _search_columns(actions, true, inv(target))
    return R, means
end

function _qim_covariance(R, means)
    C = R' * R
    if !isnothing(means)
        C .-= means * means'
    end
    Symmetric(convert(Matrix{Float64}, C))
end
#---------------------------------------------------------------------------------------------------
"""
Simplify a basis of candidate solutions by column elimination and normalization.
"""
function simplify(h)
    n = size(h, 2)
    for i in 1:n
        j = findfirst(x -> abs(x) > 1e-7, h[:,i])
        isnothing(j) && continue
        for k in 1:n
            isequal(k, i) && continue
            h[:,k] .-= h[j,k] / h[j,i] * h[:,i]
        end
    end
    for i in 1:n
        j = findfirst(x -> abs(x) > 1e-7, h[:,i])
        isnothing(j) && continue
        h[:,i] ./= h[j,i]
    end
    for i in eachindex(h)
        abs(h[i]) < 1e-10 && (h[i] = 0.0)
    end
    h
end
