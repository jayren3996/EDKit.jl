const _PackedSectorBasis = Union{TranslationOrbitBasis, DiscreteOrbitBasis, AbelianBasis}
const _SECTOR_LOOKUP_BUDGET = 64 * 2^20
const _SECTOR_PREP_VISITS = 8_000_000
const _EMPTY_SECTOR_STATE = typemax(UInt)

# Store only the product-to-sector embedding. The hash table uses a fixed
# capacity so a dilute sector cannot allocate in proportion to 2^L or grow
# past the budget while it is being populated.
struct _SectorHash
    states::Vector{UInt}
end

@inline function _sector_slot(lookup::_SectorHash, state::UInt)
    mask = UInt(length(lookup.states) - 1)
    pos = hash(state) & mask
    @inbounds while true
        candidate = lookup.states[pos + 1]
        (candidate == state || candidate == _EMPTY_SECTOR_STATE) && return pos + 1
        pos = (pos + 1) & mask
    end
end

@inline function _product_index(lookup::_SectorHash, state::UInt)
    slot = _sector_slot(lookup, state)
    @inbounds lookup.states[slot] == state ? slot : 0
end

_sector_insert_index!(lookup, state) = _product_index(lookup, state)
function _sector_insert_index!(lookup::_SectorHash, state)
    slot = _sector_slot(lookup, state)
    @inbounds lookup.states[slot] = state
    slot
end

struct _SectorBraTable{T,I}
    codes::Vector{I}
    values::Vector{T}
end

_sector_bra_storage(T, ::Type{Nothing}, n) = Vector{T}(undef, n)
_sector_bra_storage(T, ::Type{I}, n) where I = _SectorBraTable(Vector{I}(undef, n), T[])
_sector_bra_index(::Vector) = nothing
_sector_bra_index(::_SectorBraTable{T,I}) where {T,I} = Dict{T,I}()
_sector_bra_eltype(::Union{Vector{T},_SectorBraTable{T}}) where T = T
@inline _sector_bra(bra::Vector, slot) = @inbounds bra[slot]
@inline _sector_bra(bra::_SectorBraTable, slot) = @inbounds bra.values[bra.codes[slot]]

function _set_sector_bra!(bra::Vector, ::Nothing, slot, value)
    bra[slot] = value
    true
end

function _set_sector_bra!(bra::_SectorBraTable{T,I}, index, slot, value) where {T,I}
    code = get(index, value, zero(I))
    if iszero(code)
        length(bra.values) == typemax(I) && return false
        push!(bra.values, value)
        code = I(length(bra.values))
        index[value] = code
    end
    bra.codes[slot] = code
    true
end

struct _SectorLookup{C,K}
    rows::Vector{Int32}
    bra::C
    states::K
end

_SectorLookup(T, I, states, n) = _SectorLookup(zeros(Int32, n), _sector_bra_storage(T, I, n), states)

@inline function _sector_destination(lookup::_SectorLookup, state)
    slot = _product_index(lookup.states, state)
    iszero(slot) && return Int32(0), slot
    @inbounds return lookup.rows[slot], slot
end

struct _SectorRepresentatives
    states::Vector{UInt}
    inverse_ket::Vector{Float64}
end

struct _SectorOrbitMembers
    states::Vector{UInt}
    starts::Vector{Int}
end

struct _SectorPlan{T,S,D,U}
    terms::T
    sources::S
    destination::D
    ungrouped::U
end

_sector_group_order(b::_PackedSectorBasis, limit) = min(order(b), limit + 1)
function _sector_group_order(b::AbelianBasis, limit)
    n = 1
    for period in b.G.g
        n > limit ÷ period && return limit + 1
        n *= period
    end
    n
end

_sector_preserves_weight(::_PackedSectorBasis) = true
_sector_preserves_weight(::Union{FlipBasis,ParityFlipBasis,TranslationFlipBasis}) = false
_sector_preserves_weight(b::AbelianBasis) = !any(any, b.G.inv)

function _sector_bra_codes(basis, group_order)
    group_order > typemax(UInt16) && return Nothing, 0
    # There is one normalization per allowed orbit size (a divisor of the
    # group order), times at most one phase per group action. A fermion
    # boundary crossing can supply either sign for a given translation.
    divisors = 0
    for d in 1:isqrt(group_order)
        iszero(group_order % d) && (divisors += d^2 == group_order ? 1 : 2)
    end
    max_values = divisors * group_order * (basis isa TranslationalFermionBasis ? 2 : 1)
    code_type = max_values <= typemax(UInt8) ? UInt8 : max_values <= typemax(UInt16) ? UInt16 : Nothing
    # Bound the coefficient vector and its temporary interning dictionary.
    code_type, code_type === Nothing ? 0 : 128max_values
end

# Normalized orbit members have |ket|^2 = 1 / orbit size. Count them
# before allocating anything: some allowed sectors contain only a small
# fraction of the full product space.
function _sector_member_count(b, group_order, limit)
    n = 0
    for j in 1:size(b, 2)
        count = round(Int, abs2(group_order / norm(b, j)))
        n += count
        n > limit && return nothing
    end
    n
end

function _sector_lookup(basis, full_dim, members, budget, code_type)
    T = eltype(basis)
    entry_bytes = sizeof(Int32) + sizeof(code_type === Nothing ? T : code_type)
    # At most 1/2 full, so absent states terminate without resizing.
    capacity = nextpow(2, 2members)
    hash_bytes = capacity * (sizeof(UInt) + entry_bytes)
    # A fixed-weight sector can rank words in its charge space, with holes
    # for states excluded by the momentum or a constraint. Compare it with
    # a direct table before choosing whether to keep the full product range.
    direct_budget = min(budget, hash_bytes)
    direct_bytes = full_dim <= direct_budget ÷ entry_bytes ? full_dim * entry_bytes : direct_budget
    if basis.B == 2 && _sector_preserves_weight(basis)
        L = length(basis)
        rank_budget = direct_bytes - ((1 << (L ÷ 2)) + (1 << cld(L, 2))) * sizeof(Int)
        if rank_budget > 0
            weight = count_ones(UInt(content(basis, 1) - 1))
            ranked_dim = binomial(L, weight)
            if members <= ranked_dim <= rank_budget ÷ entry_bytes &&
               all(j -> count_ones(UInt(content(basis, j) - 1)) == weight, 1:size(basis, 2))
                return _SectorLookup(T, code_type, _fixed_binary_lookup(L, weight), ranked_dim)
            end
        end
    end
    if full_dim <= direct_budget ÷ entry_bytes
        return _SectorLookup(T, code_type, _FullProductLookup(), full_dim)
    end
    hash_bytes <= budget || return nothing
    _SectorLookup(T, code_type, _SectorHash(fill(_EMPTY_SECTOR_STATE, capacity)), capacity)
end

function _sector_full_dimension(basis)
    1 <= basis.B <= typemax(Int) || return nothing
    dim = 1
    base = Int(basis.B)
    limit = typemax(Int) ÷ base
    for _ in 1:length(basis)
        dim > limit && return nothing
        dim *= base
    end
    dim
end

function _prepare_sector(opt, source, dest)
    source === dest && source isa _PackedSectorBasis || return nothing
    full_dim = _sector_full_dimension(source)
    full_dim === nothing && return nothing
    n = size(source, 2)
    iszero(n) && return nothing
    group_limit = _SECTOR_PREP_VISITS ÷ n
    group_order = _sector_group_order(source, group_limit)
    1 <= group_order <= group_limit || return nothing
    source isa AbelianBasis && !_commuting_generators(source.G) && return nothing

    members = _sector_member_count(source, group_order, _SECTOR_PREP_VISITS)
    members === nothing && return nothing
    representative = _uses_representative(opt, source, dest)
    source_bytes = representative ? n * (sizeof(UInt) + sizeof(Float64)) :
        members * sizeof(UInt) + (n + 1) * sizeof(Int)
    # The shared orbit iterator deduplicates noncyclic orbits in a reusable
    # set. Allow for its storage and transient resizing as well.
    scratch_bytes = source isa PureTranslationOrbitBasis ? 0 : 96group_order
    code_type, code_bytes = _sector_bra_codes(source, group_order)
    budget = _SECTOR_LOOKUP_BUDGET - source_bytes - scratch_bytes - code_bytes
    lookup = _sector_lookup(source, full_dim, members, budget, code_type)
    lookup === nothing && return nothing
    binary = source.B == 2
    terms = binary ? _compile_binary_terms(opt) : _compile_radix_terms(opt, source, UInt)
    terms === nothing && return nothing
    grouped = if binary && eltype(source) <: Union{Float64,ComplexF64}
        _group_binary_terms(terms, length(source), n)
    else
        terms
    end

    states = Vector{UInt}(undef, representative ? n : members)
    sources = representative ? _SectorRepresentatives(states, Vector{Float64}(undef, n)) :
        _SectorOrbitMembers(states, Vector{Int}(undef, n + 1))
    _fill_sector_lookup!(lookup, sources, source, group_order, members) || return nothing
    ungrouped = grouped === terms ? nothing : terms
    _SectorPlan(grouped, sources, lookup, ungrouped)
end

function _fill_sector_lookup!(lookup, sources, basis, group_order, members)
    dgt, workspace = _orbit_workspace(basis)
    bra_index = _sector_bra_index(lookup.bra)
    base = UInt(basis.B)
    pos = Ref(0)
    valid = Ref(true)
    representatives = sources isa _SectorRepresentatives
    for col in 1:size(basis, 2)
        if representatives
            sources.states[col] = UInt(content(basis, col) - 1)
            sources.inverse_ket[col] = group_order / norm(basis, col)
        else
            sources.starts[col] = pos[] + 1
        end
        _foreach_orbit(basis, col, dgt, workspace) do digits, ket
            valid[] || return
            if pos[] == members
                valid[] = false
                return
            end
            state = index(digits; base) - one(UInt)
            pos[] += 1
            slot = _sector_insert_index!(lookup.states, state)
            if iszero(slot) || !iszero(lookup.rows[slot])
                valid[] = false
                return
            end
            valid[] = _set_sector_bra!(lookup.bra, bra_index, slot, conj(ket))
            valid[] || return
            lookup.rows[slot] = Int32(col)
            representatives || (sources.states[pos[]] = state)
        end
        valid[] || return false
    end
    representatives || (sources.starts[end] = pos[] + 1)
    pos[] == members
end

_sector_terms(plan::_SectorPlan, y, x, α) = plan.terms
function _sector_terms(plan::_SectorPlan{Vector{_BinaryTerm{T}}}, y, x, α) where T
    value_type = promote_type(T, _sector_bra_eltype(plan.destination.bra))
    if !isnothing(plan.ungrouped) && !_native_binary_aggregation(value_type, y, x, α)
        return plan.ungrouped
    end
    plan.terms
end

function _add_matrixfree!(y, plan::_SectorPlan{T,_SectorRepresentatives}, x, α) where T
    sources = plan.sources
    terms = _sector_terms(plan, y, x, α)
    # By commutation, the contribution of the whole orbit is the
    # representative contribution divided by its ket amplitude.
    for col in eachindex(sources.states)
        @inbounds coeff = (α * x[col]) * sources.inverse_ket[col]
        @inbounds _add_sector_transitions!(y, terms, plan.destination, sources.states[col], coeff)
    end
    y
end

function _add_matrixfree!(y, plan::_SectorPlan{T,_SectorOrbitMembers}, x, α) where T
    sources = plan.sources
    terms = _sector_terms(plan, y, x, α)
    for col in 1:length(sources.starts)-1
        @inbounds coeff = α * x[col]
        @inbounds for pos in sources.starts[col]:sources.starts[col + 1]-1
            state = sources.states[pos]
            slot = _product_index(plan.destination.states, state)
            bra = _sector_bra(plan.destination.bra, slot)
            _add_sector_transitions!(y, terms, plan.destination, state, conj(bra) * coeff)
        end
    end
    y
end

@inline _foreach_sector_transition(f, terms::Vector{<:_BinaryTerm}, state) =
    _foreach_binary_transition(f, terms, state)
@inline _foreach_sector_transition(f, terms::Vector{<:_RadixTerm}, state) =
    _foreach_radix_transition(f, terms, state)

@inline function _add_sector_transitions!(y, terms, destination, state, coeff)
    _foreach_sector_transition(terms, state) do out_state, value
        row, slot = _sector_destination(destination, out_state)
        if !iszero(row)
            bra = _sector_bra(destination.bra, slot)
            @inbounds y[row] += (bra * value) * coeff
        end
    end
end
