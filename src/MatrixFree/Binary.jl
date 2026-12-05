# Local transition tables use zero-based product states with site 1 in the
# highest bit. A coefficient and an XOR mask replace the digits affected by
# each stored local entry. Compact Jordan–Wigner terms use the same tables,
# with the sign computed from a parity mask over their unchanged modes.
struct _BinarySlice
    mask::UInt
    physical_shift::Int
    local_shift::Int
end

struct _BinaryTerm{T}
    slice::_BinarySlice
    extra_slices::Vector{_BinarySlice}
    parity_mask::UInt
    columns::Vector{Int}
    flips::Vector{UInt}
    values::Vector{T}
    preserves_weight::Bool
end

function _binary_slices(shifts)
    slices = _BinarySlice[]
    k = length(shifts)
    while k > 0
        shift = shifts[k]
        local_shift = length(shifts) - k
        width = 1
        while k > 1 && shifts[k - 1] == shifts[k] + 1
            width += 1
            k -= 1
        end
        push!(slices, _BinarySlice(((one(UInt) << width) - 1) << shift, shift, local_shift))
        k -= 1
    end
    isempty(slices) && push!(slices, _BinarySlice(0, 0, 0))
    slices
end

@inline function _binary_deposit(bits, slices)
    state = zero(UInt)
    for slice in slices
        state |= ((UInt(bits) >> slice.local_shift) << slice.physical_shift) & slice.mask
    end
    state
end

function _binary_term(M::SparseMatrixCSC, shifts, parity_mask, transpose::Bool)
    table = transpose ? sparse(Base.transpose(M)) : M
    slices = _binary_slices(shifts)
    flips = Vector{UInt}(undef, nnz(table))
    rows = rowvals(table)
    preserves_weight = true
    for col in axes(table, 2), p in nzrange(table, col)
        row_bits, col_bits = rows[p] - 1, col - 1
        preserves_weight &= count_ones(row_bits) == count_ones(col_bits)
        flips[p] = _binary_deposit(row_bits ⊻ col_bits, slices)
    end
    _BinaryTerm(first(slices), slices[2:end], parity_mask, Vector{Int}(SparseArrays.getcolptr(table)),
        flips, copy(nonzeros(table)), preserves_weight)
end

function _binary_term(M::_JWLocalMatrix, shifts, _, transpose::Bool)
    ends = M.prefix ? [last(shifts)] : [first(shifts), last(shifts)]
    parity_mask = zero(UInt)
    for k in (M.prefix ? 1 : 2):(length(shifts) - 1)
        parity_mask |= one(UInt) << shifts[k]
    end
    _binary_term(M.endpoint, ends, parity_mask, transpose)
end

function _compile_binary_terms(opt::Operator; transpose::Bool=false)
    L = length(opt.B)
    0 <= L < 8sizeof(UInt) || return nothing
    terms = Vector{_BinaryTerm{_term_eltype(opt)}}(undef, length(opt))
    for k in eachindex(opt.M, opt.I)
        M, sites = opt.M[k], opt.I[k]
        M isa Union{SparseMatrixCSC,_JWLocalMatrix} || return nothing
        all(site -> 1 <= site <= L, sites) && allunique(sites) || return nothing
        # Local matrix dimensions are signed machine integers.
        length(sites) < 8sizeof(Int) - 1 || return nothing
        dim = one(Int) << length(sites)
        size(M) == (dim, dim) || return nothing
        terms[k] = _binary_term(M, L .- sites, zero(UInt), transpose)
    end
    terms
end

@inline _binary_extract(state, slice) = ((state & slice.mask) >> slice.physical_shift) << slice.local_shift

@inline function _binary_column(term, state)
    bits = _binary_extract(state, term.slice)
    @inbounds for slice in term.extra_slices
        bits |= _binary_extract(state, slice)
    end
    Int(bits) + 1
end

@inline function _fold_binary_transitions(f, acc, term::_BinaryTerm, state::UInt)
    col = _binary_column(term, state)
    @inbounds begin
        first = term.columns[col]
        last = term.columns[col + 1] - 1
        first > last && return acc
        odd = isodd(count_ones(state & term.parity_mask))
        for p in first:last
            value = term.values[p]
            acc = f(acc, state ⊻ term.flips[p], odd ? -value : value)
        end
    end
    acc
end

@inline function _fold_binary_transitions(f, acc, terms::Vector{<:_BinaryTerm}, state::UInt)
    for term in terms
        acc = _fold_binary_transitions(f, acc, term, state)
    end
    acc
end

@inline function _foreach_binary_transition(f, terms, state::UInt)
    _fold_binary_transitions(nothing, terms, state) do _, output, value
        f(output, value)
        nothing
    end
end

struct _FullProductLookup end
@inline _product_index(::_FullProductLookup, state) = Int(state) + 1

struct _SortedProductLookup{T<:Integer}
    indices::Vector{T}
    label_offset::T
end
@inline _product_index(lookup::_SortedProductLookup, state) = binary_search(lookup.indices, state + lookup.label_offset)

# Use the leading bits of a product index to narrow searches in a projected
# basis. The boundaries refer to its existing sorted representative array.
struct _BucketedProductLookup{T<:Integer}
    indices::Vector{T}
    shift::Int
    starts::Vector{Int}
    label_offset::T
end

function _projected_product_lookup(indices::Vector{T}, label_offset::T=one(T);
                                   max_entries=1 << 18) where {T<:Integer}
    if length(indices) < 1024 || !isbitstype(T)
        return _SortedProductLookup(indices, label_offset)
    end
    entries = min(length(indices) ÷ 16, max_entries)
    span = last(indices) - first(indices)
    span_bits = 8sizeof(T) - leading_zeros(span)
    bucket_bits = 8sizeof(Int) - leading_zeros(entries)
    shift = max(0, span_bits - bucket_bits)
    count = Int(span >> shift) + 1
    starts = Vector{Int}(undef, count + 1)
    bucket = 1
    for i in eachindex(indices)
        next = Int((indices[i] - first(indices)) >> shift) + 1
        while bucket <= next
            starts[bucket] = i
            bucket += 1
        end
    end
    starts[end] = length(indices) + 1
    _BucketedProductLookup(indices, shift, starts, label_offset)
end

@inline function _product_index(lookup::_BucketedProductLookup, state)
    label = state + lookup.label_offset
    indices = lookup.indices
    first(indices) <= label <= last(indices) || return 0
    bucket = Int((label - first(indices)) >> lookup.shift) + 1
    @inbounds lo, hi = lookup.starts[bucket], lookup.starts[bucket + 1] - 1
    i = searchsortedfirst(indices, label, lo, hi, Base.Order.Forward)
    @inbounds i <= hi && indices[i] == label ? i : 0
end

@inline _product_state(::_FullProductLookup, row) = UInt(row - 1)
@inline _product_state(states::Vector{UInt}, row) = @inbounds states[row]

struct _HashedBinaryLookup
    indices::Dict{UInt,Int}
end
@inline _product_index(lookup::_HashedBinaryLookup, state::UInt) = get(lookup.indices, state, 0)

# Rank a fixed-weight word from two small tables. Prefix offsets count all
# valid words with a smaller high part. Suffix ranks count preceding low
# parts of the same weight. The tables have O(2^(L/2)) entries in total.
struct _FixedBinaryLookup
    weight::Int
    low_bits::Int
    low_mask::UInt
    offsets::Vector{Int}
    ranks::Vector{Int}
end

@inline function _fixed_binary_rank(lookup::_FixedBinaryLookup, state::UInt)
    high, low = Int(state >> lookup.low_bits), Int(state & lookup.low_mask)
    @inbounds lookup.offsets[high + 1] + lookup.ranks[low + 1]
end
@inline function _product_index(lookup::_FixedBinaryLookup, state::UInt)
    count_ones(state) == lookup.weight ? _fixed_binary_rank(lookup, state) : 0
end

struct _KnownFixedBinaryLookup
    lookup::_FixedBinaryLookup
end
@inline _product_index(lookup::_KnownFixedBinaryLookup, state::UInt) = _fixed_binary_rank(lookup.lookup, state)

function _fixed_binary_lookup(L, weight)
    low_bits = L ÷ 2
    high_bits = L - low_bits
    ranks = Vector{Int}(undef, 1 << low_bits)
    counts = zeros(Int, low_bits + 1)
    for low in 0:(length(ranks) - 1)
        count = count_ones(low) + 1
        counts[count] += 1
        ranks[low + 1] = counts[count]
    end
    offsets = Vector{Int}(undef, 1 << high_bits)
    offset = 0
    for high in 0:(length(offsets) - 1)
        offsets[high + 1] = offset
        low_weight = weight - count_ones(high)
        0 <= low_weight <= low_bits && (offset += counts[low_weight + 1])
    end
    _FixedBinaryLookup(weight, low_bits, (one(UInt) << low_bits) - 1, offsets, ranks)
end

const _BINARY_WORD_BITS = 8sizeof(UInt)
const _BINARY_WORD_SHIFT = trailing_zeros(_BINARY_WORD_BITS)

# For dense subsets, a bit per state and a weight prefix per word provide an
# exact rank using two reads and one popcount. We use the bitmap only when it
# takes no more space than a hash-based index and fits an absolute cap.
struct _BitmapBinaryLookup
    words::Vector{UInt}
    offsets::Vector{UInt32}
end

function _bitmap_binary_lookup(states, L)
    count = max(one(UInt), (one(UInt) << L) >> _BINARY_WORD_SHIFT)
    bytes_per_word = sizeof(UInt) + sizeof(UInt32)
    count <= (8 * 1024^2) ÷ bytes_per_word || return nothing
    count * bytes_per_word <= 24 * length(states) || return nothing
    length(states) <= typemax(UInt32) || return nothing
    words = zeros(UInt, Int(count))
    for state in states
        i = Int(state >> _BINARY_WORD_SHIFT) + 1
        @inbounds words[i] |= one(UInt) << (state & (_BINARY_WORD_BITS - 1))
    end
    offsets = Vector{UInt32}(undef, length(words))
    weight = 0
    for i in eachindex(words)
        offsets[i] = weight
        weight += count_ones(words[i])
    end
    _BitmapBinaryLookup(words, offsets)
end

@inline function _product_index(lookup::_BitmapBinaryLookup, state::UInt)
    i = Int(state >> _BINARY_WORD_SHIFT) + 1
    mask = one(UInt) << (state & (_BINARY_WORD_BITS - 1))
    @inbounds word = lookup.words[i]
    iszero(word & mask) && return 0
    @inbounds Int(lookup.offsets[i]) + count_ones(word & (mask - 1)) + 1
end

struct _SpeciesBinaryLookup
    modes::Int
    mask::UInt
    tables::Vector{_FixedBinaryLookup}
    dimensions::Vector{Int}
end

function _species_binary_lookup(states, b::SpinfulFermionBasis)
    L, S = b.L, b.S
    entries = (one(UInt) << (L ÷ 2)) + (one(UInt) << (L - L ÷ 2))
    (isempty(states) || entries > length(states) ÷ S) && return nothing
    mask = (one(UInt) << L) - 1
    weights = [count_ones((first(states) >> ((s - 1) * L)) & mask) for s in 1:S]
    dimensions = [binomial(L, w) for w in weights]
    prod(dimensions) == length(states) || return nothing
    for state in states, s in 1:S
        count_ones((state >> ((s - 1) * L)) & mask) == weights[s] || return nothing
    end
    tables = [_fixed_binary_lookup(L, w) for w in weights]
    _SpeciesBinaryLookup(L, mask, tables, dimensions)
end
_species_binary_lookup(states, b) = nothing

@inline function _product_index(lookup::_SpeciesBinaryLookup, state::UInt)
    index = 0
    stride = 1
    @inbounds for s in eachindex(lookup.tables, lookup.dimensions)
        table = lookup.tables[s]
        occupation = state & lookup.mask
        count_ones(occupation) == table.weight || return 0
        index += stride * (_fixed_binary_rank(table, occupation) - 1)
        stride *= lookup.dimensions[s]
        state >>= lookup.modes
    end
    index + 1
end

function _binary_lookup(states::Vector{UInt}, basis)
    L = length(basis)
    length(states) == one(UInt) << L && return _FullProductLookup()
    low_bits = L ÷ 2
    table_entries = (one(UInt) << low_bits) + (one(UInt) << (L - low_bits))
    if !isempty(states) && table_entries <= length(states)
        weight = count_ones(first(states))
        if binomial(L, weight) == length(states) && all(s -> count_ones(s) == weight, states)
            return _fixed_binary_lookup(L, weight)
        end
    end
    bitmap = _bitmap_binary_lookup(states, L)
    isnothing(bitmap) || return bitmap
    species = _species_binary_lookup(states, basis)
    isnothing(species) || return species
    length(states) >= 65_536 && return _projected_product_lookup(states, zero(UInt))
    _HashedBinaryLookup(Dict(state => i for (i, state) in enumerate(states)))
end

const _ExplicitBinaryProductBasis = Union{ProjectedBasis,SpinlessFermionBasis,SpinfulFermionBasis}
const _BinaryProductBasis = Union{TensorBasis,_ExplicitBinaryProductBasis}

@inline _product_state(b::_ExplicitBinaryProductBasis, row) = @inbounds UInt(b.I[row]) - one(UInt)

_binary_states(::TensorBasis) = _FullProductLookup()
function _binary_states(b::_ExplicitBinaryProductBasis)
    limit = one(UInt) << length(b)
    states = Vector{UInt}(undef, length(b.I))
    previous = zero(UInt)
    for (k, index) in enumerate(b.I)
        previous < index <= limit || return nothing
        previous = UInt(index)
        states[k] = previous - 1
    end
    states
end

# Separating a frequently used diagonal avoids repeated source lookup and
# memory traffic. The cache is bounded and used only for an identical pair of
# explicit product bases. Off-diagonal transitions remain streamed.
function _split_binary_diagonal(terms::Vector{_BinaryTerm{T}}, states::Vector{UInt}) where T
    T <: Union{Float64,ComplexF64} || return terms, nothing
    1024 <= length(states) <= (8 * 1024^2) ÷ sizeof(T) || return terms, nothing
    count(term -> any(iszero, term.flips), terms) >= 4 || return terms, nothing
    diagonal = zeros(T, length(states))
    present = falses(length(states))
    off_diagonal = _BinaryTerm{T}[]
    for term in terms
        if !any(iszero, term.flips)
            push!(off_diagonal, term)
            continue
        end
        cols = similar(term.columns)
        diagonal_positions = zeros(Int, length(cols) - 1)
        flips = UInt[]
        values = T[]
        @inbounds for col in eachindex(diagonal_positions)
            cols[col] = length(flips) + 1
            for p in term.columns[col]:(term.columns[col + 1] - 1)
                if iszero(term.flips[p])
                    diagonal_positions[col] = p
                else
                    push!(flips, term.flips[p])
                    push!(values, term.values[p])
                end
            end
        end
        cols[end] = length(flips) + 1
        isempty(flips) || push!(off_diagonal, _BinaryTerm(term.slice, term.extra_slices,
            term.parity_mask, cols, flips, values, term.preserves_weight))
        @inbounds for row in eachindex(states)
            state = states[row]
            p = diagonal_positions[_binary_column(term, state)]
            iszero(p) && continue
            value = term.values[p]
            odd = isodd(count_ones(state & term.parity_mask))
            diagonal[row] += odd ? -value : value
            present[row] = true
        end
    end
    all(isfinite, diagonal) || return terms, nothing
    off_diagonal, (diagonal, all(present) ? nothing : present)
end

struct _BinaryProductPlan{T,S,D,C}
    terms::Vector{_BinaryTerm{T}}
    source::S
    target::D
    diagonal::C
    ungrouped::Union{Nothing,Vector{_BinaryTerm{T}}}
end

_prepare_binary_product(opt, source, target) = nothing
function _prepare_binary_product(opt, source::_BinaryProductBasis, target::_BinaryProductBasis)
    source.B == target.B == 2 || return nothing
    0 <= length(source) == length(target) == length(opt.B) < 8sizeof(UInt) || return nothing
    terms = _compile_binary_terms(opt; transpose=true)
    isnothing(terms) && return nothing
    if isempty(terms) || iszero(size(source, 1)) || iszero(size(target, 1))
        full = _FullProductLookup()
        return _BinaryProductPlan(empty!(terms), full, full, nothing, nothing)
    end
    source_states = _binary_states(source)
    target_states = source === target ? source_states : _binary_states(target)
    (isnothing(source_states) || isnothing(target_states)) && return nothing
    lookup = source_states isa _FullProductLookup ? source_states : _binary_lookup(source_states, source)
    if lookup isa _FixedBinaryLookup && source === target && all(term -> term.preserves_weight, terms)
        lookup = _KnownFixedBinaryLookup(lookup)
    end
    diagonal = nothing
    original_terms = terms
    if source === target && target_states isa Vector{UInt}
        terms, diagonal = _split_binary_diagonal(terms, target_states)
        terms = _group_binary_terms(terms, length(target), length(target_states))
    end
    ungrouped = terms === original_terms ? nothing : original_terms
    _BinaryProductPlan(terms, lookup, target_states, diagonal, ungrouped)
end

# Ordinary calls read live basis labels and compile only short local tables.
# The rank tables and local workspace are capped independently of the basis size.
_oneshot_term_size(M) = 4097
_oneshot_term_size(M::SparseMatrixCSC) = nnz(M) + size(M, 2)
_oneshot_term_size(M::_JWLocalMatrix) = _oneshot_term_size(M.endpoint)

_prepare_oneshot_binary_product(opt::Operator) = nothing
function _prepare_oneshot_binary_product(opt::Operator{T,B}) where {T<:Number,B<:_ExplicitBinaryProductBasis}
    b = opt.B
    L, n = length(b), length(b.I)
    b.B == 2 && 0 < L < 8sizeof(UInt) && n >= 1024 || return nothing
    Ti = eltype(b.I)
    isbitstype(Ti) && sizeof(Ti) <= sizeof(UInt) || return nothing
    0 < first(b.I) <= last(b.I) <= one(UInt) << L || return nothing
    0 < length(opt) <= 64 && sum(_oneshot_term_size, opt.M) <= min(n, 4096) || return nothing
    weight = count_ones(UInt(first(b.I)) - 1)
    fixed_weight = L <= 20 && n == binomial(L, weight)
    previous = zero(Ti)
    for i in b.I
        previous < i || return nothing
        fixed_weight = fixed_weight && count_ones(UInt(i) - 1) == weight
        previous = i
    end
    terms = _compile_binary_terms(opt; transpose=true)
    isnothing(terms) && return nothing
    if fixed_weight
        ranks = _fixed_binary_lookup(L, weight)
        lookup = all(t -> t.preserves_weight, terms) ? _KnownFixedBinaryLookup(ranks) : ranks
    else
        lookup = _projected_product_lookup(b.I; max_entries=256)
    end
    _BinaryProductPlan(terms, lookup, b, nothing, nothing)
end

function _add_action!(target::StridedVector, H::Operator{T,B}, rhs::StridedVector, α) where {T<:Number,B<:_ExplicitBinaryProductBasis}
    plan = _prepare_oneshot_binary_product(H)
    isnothing(plan) && return _apply_columns!(target, H, axes(rhs, 1), rhs, α)
    _apply_binary_product!(target, plan, rhs, α)
end

_apply_binary_diagonal!(target, ::Nothing, rhs, α, range) = nothing

function _apply_binary_diagonal!(target, cached, rhs, α, range)
    diagonal, present = cached
    @inbounds @simd for row in range
        if isnothing(present) || present[row]
            target[row] += diagonal[row] * (α * rhs[row])
        end
    end
    nothing
end

# Combining coefficients is valid at their native working precision. A
# wider input or a differently typed destination can use the original, local
# contributions through the same packed state lookup.
function _native_binary_aggregation(::Type{T}, target, rhs, α) where T
    Tout = eltype(target)
    Tout <: Union{Float64,ComplexF64} && promote_type(T, Tout, eltype(rhs), typeof(α)) === Tout
end

function _binary_product_terms(plan::_BinaryProductPlan{T}, target, rhs, α) where T
    if !isnothing(plan.ungrouped) && !_native_binary_aggregation(T, target, rhs, α)
        return plan.ungrouped, nothing
    end
    plan.terms, plan.diagonal
end

function _apply_binary_product!(target, plan::_BinaryProductPlan, rhs, α, range=axes(target, 1))
    terms, diagonal = _binary_product_terms(plan, target, rhs, α)
    _apply_binary_diagonal!(target, diagonal, rhs, α, range)
    @inbounds for row in range
        state = _product_state(plan.target, row)
        _foreach_binary_transition(terms, state) do source, value
            col = _product_index(plan.source, source)
            iszero(col) || (target[row] += value * (α * rhs[col]))
        end
    end
    target
end

function _apply_binary_product!(target::StridedVector, plan::_BinaryProductPlan, rhs, α,
                                range=axes(target, 1))
    terms, diagonal = _binary_product_terms(plan, target, rhs, α)
    _apply_binary_diagonal!(target, diagonal, rhs, α, range)
    @inbounds for row in range
        state = _product_state(plan.target, row)
        target[row] = _fold_binary_transitions(target[row], terms, state) do acc, source, value
            col = _product_index(plan.source, source)
            iszero(col) && return acc
            convert(eltype(target), acc + value * (α * rhs[col]))
        end
    end
    target
end

function _add_matrixfree!(target, plan::_BinaryProductPlan, rhs, α)
    isempty(plan.terms) && isnothing(plan.diagonal) && return target
    n = length(target)
    if Threads.nthreads() > 1 && n >= 32_768 && target isa StridedVector && rhs isa StridedVector
        chunk = max(8192, cld(n, 4 * Threads.nthreads()))
        Threads.@threads for first_row in 1:chunk:n
            last_row = first_row + min(chunk - 1, n - first_row)
            _apply_binary_product!(target, plan, rhs, α, first_row:last_row)
        end
        return target
    end
    _apply_binary_product!(target, plan, rhs, α)
end
