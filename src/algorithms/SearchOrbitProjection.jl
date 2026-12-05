const _SearchOrbitBasis = Union{TranslationOrbitBasis,DiscreteOrbitBasis,AbelianBasis}
const _SearchExactReal = Union{Integer,Rational,Float16,Float32,Float64}

_search_projection_relative_error(o, matrix) =
    8 * eps(real(float(one(eltype(matrix))))) * order(o.B) * length(o)

function _search_near_scalar(matrix, relative_error)
    shift = matrix[1, 1]
    isfinite(shift) && !iszero(shift) || return false
    tolerance = relative_error * abs(shift)
    for j in axes(matrix, 2)
        abs(matrix[j, j] - shift) <= tolerance || return false
    end
    if matrix isa SparseMatrixCSC
        for j in axes(matrix, 2), p in nzrange(matrix, j)
            rowvals(matrix)[p] == j || abs(nonzeros(matrix)[p]) <= tolerance || return false
        end
    else
        for j in axes(matrix, 2), i in axes(matrix, 1)
            i == j || abs(matrix[i, j]) <= tolerance || return false
        end
    end
    true
end

_search_projected_matrix(o, matrix) = matrix

function _search_projected_matrix(o::Operator, matrix)
    o.B isa _SearchOrbitBasis || return matrix
    T = _term_eltype(o)
    T <: Union{_SearchExactReal,Complex{<:_SearchExactReal}} || return matrix
    # Revisit directions whose entries are comparable to the roundoff from
    # summing local contributions over an orbit. This only schedules a recheck.
    local_scale = sum(o.M; init=0.0) do term
        maximum(z -> abs(float(z)), nonzeros(_search_local_matrix(term)); init=0.0)
    end
    isfinite(local_scale) && !iszero(local_scale) || return matrix
    relative_error = _search_projection_relative_error(o, matrix)
    tolerance = relative_error * local_scale
    entries = matrix isa SparseMatrixCSC ? nonzeros(matrix) : matrix
    any(z -> !(abs(z) <= tolerance), entries) && return matrix
    o.B isa AbelianBasis && !_commuting_generators(o.B.G) && return matrix
    _has_jw_parity(o) && return _search_phase_refinement(o, matrix)

    diagonals = diag.(o.M)
    selected = findall(d -> any(!iszero, nonzeros(d)), diagonals)
    isempty(selected) && return _search_phase_refinement(o, matrix)
    all(i -> all(isfinite, nonzeros(diagonals[i])), selected) || return matrix

    # Treat the stored local coefficients as exact. One shared denominator
    # lets the orbit traversal use integer addition. Ordinary spin terms
    # usually fit in machine integers, even after summing an entire orbit.
    Q = T <: Real ? Rational{BigInt} : Complex{Rational{BigInt}}
    exact = [convert(SparseVector{Q,Int}, diagonals[i]) for i in selected]
    denominator_common = big(1)
    for diagonal in exact, z in nonzeros(diagonal)
        denominator_common = lcm(denominator_common, denominator(real(z)), denominator(imag(z)))
    end
    K = T <: Real ? BigInt : Complex{BigInt}
    numerators = [SparseVector(length(d), SparseArrays.nonzeroinds(d),
                               K[z * denominator_common for z in nonzeros(d)]) for d in exact]
    bound = sum(d -> maximum(z -> abs(real(z)) + abs(imag(z)), nonzeros(d); init=big(0)),
                numerators; init=big(0)) * order(o.B)
    packed = if bound <= typemax(Int)
        S = T <: Real ? Int : Complex{Int}
        [convert(SparseVector{S,Int}, d) for d in numerators]
    else
        numerators
    end
    diagonal = _search_orbit_means(eltype(o), o.B, packed, o.I[selected], denominator_common)
    offdiagonal = copy(o.M)
    for i in selected
        m = copy(offdiagonal[i])
        for j in SparseArrays.nonzeroinds(diagonals[i]), p in nzrange(m, j)
            rowvals(m)[p] == j && (nonzeros(m)[p] = zero(T))
        end
        offdiagonal[i] = dropzeros!(m)
    end
    # A physical transition between two states in the same orbit can add to
    # the projected diagonal too. Preserve it when refining the local means.
    kept = findall(m -> any(!iszero, nonzeros(m)), offdiagonal)
    isempty(kept) && return dropzeros!(spdiagm(0 => diagonal))
    kinetic = Operator(offdiagonal[kept], o.I[kept], o.B)
    kinetic_matrix = _search_phase_refinement(kinetic)
    if any(!iszero, diagonal) && _search_phase_supported(o)
        cross_cancellation = any(zip(diag(kinetic_matrix), diagonal)) do (a, b)
            !iszero(a) && !iszero(b) && abs(a + b) <= relative_error * max(abs(a), abs(b))
        end
        cross_cancellation && return _search_phase_refinement(o)
    end
    dropzeros!(kinetic_matrix + spdiagm(0 => diagonal))
end

function _search_orbit_means(::Type{T}, b, diagonals::Vector{SparseVector{K,Int}},
                            sites, denominator_common) where {T,K}
    result = Vector{T}(undef, size(b, 1))
    dgt, workspace = _orbit_workspace(b)
    for j in eachindex(result)
        total = Ref(zero(K))
        period = Ref(0)
        _foreach_orbit(b, j, dgt, workspace) do state, _
            for (diagonal, ind) in zip(diagonals, sites)
                total[] += diagonal[index(state, ind; base=b.B)]
            end
            period[] += 1
        end
        # Equal-magnitude components give a weight of 1/period to each
        # distinct product state, independent of its momentum phase.
        if iszero(total[])
            result[j] = zero(T)
        else
            divisor = denominator_common * period[]
            value = real(total[]) // divisor
            result[j] = T <: Real ? value : complex(value, imag(total[]) // divisor)
        end
    end
    result
end
