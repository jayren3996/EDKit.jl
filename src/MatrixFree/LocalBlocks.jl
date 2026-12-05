# Combine terms within small contiguous windows. Coordinates and Jordan–Wigner
# signs come from the compiled tables, so the original site order does not
# affect eligibility and terms that cross a window boundary can stay as-is.
@inline function _binary_block_support(term)
    mask = term.slice.mask | term.parity_mask
    for slice in term.extra_slices
        mask |= slice.mask
    end
    mask
end

function _sum_binary_block(terms::Vector{_BinaryTerm{T}}, indices, width, shift, max_entries) where T
    dim = 1 << width
    mask = (UInt(dim) - 1) << shift
    columns = Vector{Int}(undef, dim + 1)
    flips, values = UInt[], T[]
    scratch = zeros(T, dim)
    touched = Int[]
    visited = falses(dim)
    for col in 1:dim
        columns[col] = length(values) + 1
        state = UInt(col - 1) << shift
        for i in indices
            _foreach_binary_transition(terms[i], state) do output, value
                row = Int(output >> shift) + 1
                @inbounds if !visited[row]
                    visited[row] = true
                    push!(touched, row)
                end
                @inbounds scratch[row] += value
            end
        end
        @inbounds for row in touched
            value = scratch[row]
            (length(values) == max_entries || !isfinite(value)) && return nothing
            push!(flips, state ⊻ (UInt(row - 1) << shift))
            push!(values, value)
            visited[row] = false
            scratch[row] = zero(T)
        end
        empty!(touched)
    end
    columns[end] = length(values) + 1
    _BinaryTerm(_BinarySlice(mask, shift, 0), _BinarySlice[], zero(UInt), columns, flips, values,
                all(i -> terms[i].preserves_weight, indices))
end

function _group_binary_terms(terms::Vector{_BinaryTerm{T}}, L, dimension) where T
    T <: Union{Float64,ComplexF64} || return terms
    length(terms) >= 4 && dimension >= 512 || return terms
    width = dimension >= 2048 ? 8 : 6
    width < L || return terms

    # Partitions are anchored at the low end of the product-state bits. Only
    # terms whose entire support fits one window can enter its local table.
    groups = [Int[] for _ in 1:cld(L, width)]
    supports = [_binary_block_support(term) for term in terms]
    for (i, mask) in pairs(supports)
        iszero(mask) && continue
        low = trailing_zeros(mask) ÷ width + 1
        high = (8sizeof(UInt) - 1 - leading_zeros(mask)) ÷ width + 1
        low == high && push!(groups[low], i)
    end

    # Limit the number of replicated input entries plus local column visits.
    # The retained tables have at most 16,384 coefficients over the entire
    # operator and never span the whole physical system.
    max_entries = min(16_384, dimension)
    work_budget = 8min(8192, dimension)
    grouped = falses(length(terms))
    result = _BinaryTerm{T}[]
    for indices in groups
        length(indices) >= 2 || continue
        support = foldl((mask, i) -> mask | supports[i], indices; init=zero(UInt))
        shift = trailing_zeros(support)
        span = 8sizeof(UInt) - leading_zeros(support) - shift
        work = 0
        for i in indices
            local_columns = length(terms[i].columns) - 1
            replicas = (1 << span) ÷ local_columns
            entries = length(terms[i].values)
            if entries > work_budget ÷ replicas
                work = work_budget + 1
                break
            end
            work += (1 << span) + replicas * entries
            work > work_budget && break
        end
        work > work_budget && continue
        work_budget -= work
        block = _sum_binary_block(terms, indices, span, shift, max_entries)
        isnothing(block) && continue
        max_entries -= length(block.values)
        grouped[indices] .= true
        push!(result, block)
    end
    isempty(result) && return terms
    append!(result, terms[.!grouped])
end
