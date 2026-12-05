#-------------------------------------------------------------------------------------------------------------------------
# Permutation network compiled from transpositions (base=2 only)
#-------------------------------------------------------------------------------------------------------------------------
"""
    BenesNetwork

A permutation network compiled from transpositions for applying a site
permutation to an integer state.  Only used when `base=2`.

Each layer is a pair `(mask, shift)` encoding disjoint swaps between bit
positions separated by `shift`. The mask marks the lower position of each
swap.
"""
struct BenesNetwork
    layers::Vector{Tuple{UInt64, Int}}   # (mask, shift) pairs
    rotation::Int                        # right rotation in sites, or -1
end

"""
    compile_benes(perm::Vector{Int}, L::Int)

Compile a site permutation into a permutation network using transposition
decomposition. Disjoint transpositions with the same shift can share a layer.

`perm[i] = j` means site `i` maps to site `j` (1-based).  In integer
representation site `i` occupies bit `L-i` (big-endian, matching EDKit's
`index()`), so the bit at position `L-i` moves to position `L-j`.
"""
function compile_benes(perm::Vector{Int}, L::Int)
    L <= 64 || error("Benes integer permutation path requires L <= 64, got L=$L")
    _validate_perm(perm, L)

    # Build bit-level permutation: bit_perm[bit_src+1] = bit_dst (0-indexed bits)
    bit_perm = Vector{Int}(undef, L)
    for i in 1:L
        bit_perm[L - i + 1] = L - perm[i]  # 0-indexed: bit (L-i) -> bit (L-perm[i])
    end

    # Decompose into transpositions using selection-sort on the bit permutation
    layers = Tuple{UInt64, Int}[]
    last_swap = zeros(Int, L)  # last layer touching each bit
    current = collect(0:L-1)  # current[pos+1] = which original bit is at position pos
    where_is = collect(0:L-1)  # where_is[bit+1] = current position of original bit

    # Precompute inverse: inv_perm[dst+1] = src such that bit_perm[src+1] = dst
    inv_perm = Vector{Int}(undef, L)
    for s in 0:L-1
        inv_perm[bit_perm[s+1]+1] = s
    end

    # bit_perm[src+1] = dst: the bit originally at position src should end at position dst
    for dst in 0:L-1
        src_bit = inv_perm[dst+1]
        cur_pos = where_is[src_bit+1]
        if cur_pos != dst
            lo, hi = minmax(dst, cur_pos)
            shift = hi - lo
            mask = UInt64(1) << lo
            # Only swaps on disjoint bits can move ahead of previous swaps.
            after = max(last_swap[lo+1], last_swap[hi+1])
            layer = findnext(pair -> pair[2] == shift, layers, after + 1)
            if isnothing(layer)
                push!(layers, (mask, shift))
                layer = length(layers)
            else
                layers[layer] = (layers[layer][1] | mask, shift)
            end
            last_swap[lo+1] = last_swap[hi+1] = layer

            other_bit = current[dst+1]
            current[dst+1], current[cur_pos+1] = current[cur_pos+1], current[dst+1]
            where_is[src_bit+1] = dst
            where_is[other_bit+1] = cur_pos
        end
    end

    rotation = L == 0 ? 0 : perm[1] - 1
    all(i -> perm[i] == mod1(i + rotation, L), eachindex(perm)) || (rotation = -1)
    BenesNetwork(layers, rotation)
end

"""
    apply_benes(bn::BenesNetwork, state::UInt64, L::Int)

Apply a compiled permutation network to an integer state, returning the permuted
state.

Uses the delta-swap technique: in each layer `(mask, shift)`, each bit marked
in `mask` is swapped with the bit `shift` positions above it.
"""
@inline function apply_benes(bn::BenesNetwork, state::UInt64, L::Int)
    @inbounds for (mask, shift) in bn.layers
        # Delta swap: swap bits at positions marked in mask with those shifted up by shift
        delta = ((state >> shift) ⊻ state) & mask
        state = state ⊻ delta ⊻ (delta << shift)
    end
    state
end

"""
    apply_perm_int(state::UInt64, perm::Vector{Int}, L::Int)

Apply a site permutation to an integer state using direct bit extraction.
Fallback when Benes network is not available or for verification.
"""
@inline function apply_perm_int(state::UInt64, perm::Vector{Int}, L::Int)
    result = UInt64(0)
    @inbounds for i in 1:L
        bit = (state >> (L - i)) & UInt64(1)
        result |= bit << (L - perm[i])
    end
    result
end

"""
    _compute_period(perm::Vector{Int}, inv::BitVector)

Compute the period of a combined permutation + inversion operation.
"""
function _compute_period(perm::Vector{Int}, inv::BitVector)
    L = length(perm)
    _validate_perm(perm, L)
    _validate_inv(inv, L)

    period = 1
    visited = falses(L)
    for start in 1:L
        visited[start] && continue

        len = 0
        flip_parity = false
        pos = start
        while !visited[pos]
            visited[pos] = true
            len += 1
            pos = perm[pos]
            flip_parity ⊻= inv[pos]
        end

        period = lcm(period, flip_parity ? 2len : len)
    end
    period
end

function _validate_perm(perm::AbstractVector{<:Integer}, L::Integer=length(perm))
    length(perm) == L ||
        error("Permutation length $(length(perm)) does not match L=$L")

    seen = falses(L)
    for p in perm
        1 <= p <= L ||
            error("Permutation entries must be integers in 1:$L")
        seen[p] &&
            error("Permutation entries must be unique")
        seen[p] = true
    end
    nothing
end

function _validate_inv(inv::AbstractVector, L::Integer)
    length(inv) == L ||
        error("Inversion mask length $(length(inv)) does not match L=$L")
    nothing
end

function _commute_affine(
    p::Vector{Int}, invp::BitVector,
    q::Vector{Int}, invq::BitVector
)
    L = length(p)
    for i in 1:L
        pos_pq = q[p[i]]
        pos_qp = p[q[i]]
        pos_pq == pos_qp || return false

        flip_pq = invp[p[i]] ⊻ invq[pos_pq]
        flip_qp = invq[q[i]] ⊻ invp[pos_qp]
        flip_pq == flip_qp || return false
    end
    true
end

function _validate_commuting_generators!(
    perms::Vector{Vector{Int}}, invs::Vector{BitVector}
)
    for i in eachindex(perms), j in i+1:length(perms)
        _commute_affine(perms[i], invs[i], perms[j], invs[j]) ||
            error("Custom symmetry generators must commute pairwise; pass allow_noncommuting_symmetries=true only for known compatible sectors")
    end
    nothing
end

#-------------------------------------------------------------------------------------------------------------------------
# Abelian Operator
#-------------------------------------------------------------------------------------------------------------------------
"""
    AbelianOperator{Tp <: Number}

Internal representation of a product of commuting cyclic symmetry generators.

An `AbelianOperator` stores enough state to iterate through all elements of a
finite Abelian group action on a digit string while tracking the accumulated
phase associated with the current group element.

This is the symmetry backend used by [`AbelianBasis`](@ref).
"""
struct AbelianOperator{Tp <: Number}
    s::Vector{Int}              # state counters (mutable odometer)
    g::Vector{Int}              # orders of each cyclic factor
    c::Vector{Vector{Tp}}       # phase tables
    phase_steps::Vector{Int}    # numerators over the common phase denominator
    phase_denominator::Int
    perm::Vector{Vector{Int}}   # permutation arrays (site i -> site perm[i])
    inv::Vector{BitVector}      # spin-inversion flags per generator
    benes::Vector{Union{Nothing, BenesNetwork}}  # compiled Benes networks
    inv_masks::Vector{UInt64}   # precomputed XOR masks for spin inversion (base=2)
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    AbelianOperator(order::Int, k::Integer, perm::Vector{Int}; inv=falses(length(perm)))

Construct one elementary cyclic generator from a permutation array.

Arguments:
- `order`: order of the cyclic group.
- `k`: momentum or character label selecting the phase representation.
- `perm`: permutation array where `perm[i] = j` means site `i` maps to site `j`.
- `inv`: BitVector indicating which sites get spin-flipped after permutation.

Returns:
- An [`AbelianOperator`](@ref) initialized at the identity group element.
"""
function AbelianOperator(order::Int, k::Integer, perm::Vector{Int}; inv=falses(length(perm)))
    L = length(perm)
    order > 0 || error("Generator order must be positive")
    _validate_perm(perm, L)
    inv_bv = BitVector(inv)
    _validate_inv(inv_bv, L)
    actual_order = _compute_period(perm, inv_bv)
    actual_order == order ||
        error("Generator order $order does not match actual action period $actual_order")

    k = Int(mod(k, order))
    divisor = gcd(k, order)
    step, denominator = k ÷ divisor, order ÷ divisor
    c = if iszero(k)
        ones(order)
    elseif denominator == 2
        [iseven(j) ? 1 : -1 for j in 0:order-1]
    else
        [cispi(2.0 * mod(widemul(step, j), denominator) / denominator) for j in 0:order-1]
    end
    bn = L <= 64 ? compile_benes(perm, L) : nothing

    # Precompute inversion mask for base=2: XOR mask with 1s at inverted sites
    inv_mask = UInt64(0)
    if L <= 64
        for i in 1:L
            if inv_bv[i]
                inv_mask |= UInt64(1) << (L - i)
            end
        end
    end
    benes_vec = Union{Nothing, BenesNetwork}[bn]
    AbelianOperator([1], [order], [c], [step], denominator, [perm], [inv_bv], benes_vec, [inv_mask])
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    +(g1::AbelianOperator, g2::AbelianOperator)

Form the direct-product combination of two commuting Abelian generators.
"""
function +(g1::AbelianOperator, g2::AbelianOperator)
    denominator = lcm(g1.phase_denominator, g2.phase_denominator)
    steps1 = g1.phase_steps .* (denominator ÷ g1.phase_denominator)
    steps2 = g2.phase_steps .* (denominator ÷ g2.phase_denominator)
    AbelianOperator(
        [g1.s; g2.s], [g1.g; g2.g], [g1.c; g2.c], [steps1; steps2], denominator,
        [g1.perm; g2.perm], [g1.inv; g2.inv],
        [g1.benes; g2.benes], [g1.inv_masks; g2.inv_masks]
    )
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    order(g::AbelianOperator)

Return the total number of group elements represented by `g`.
"""
function order(g::AbelianOperator)
    prod(g.g)
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    phase(g::AbelianOperator)

Return the current character phase associated with the internal group state of
`g`.

For labels `k_j` and generator orders `g_j`, this is
`prod_j exp(2πim * k_j * (s_j - 1) / g_j)`.
"""
function phase(g::AbelianOperator)
    p = @inbounds g.c[1][g.s[1]]
    @inbounds for i in 2:length(g.c)
        p *= g.c[i][g.s[i]]
    end
    p
end

# The character is trivial on a stabilizer element exactly when the sum of
# its phase numerators is zero modulo the common denominator.
@inline function _phase_is_one(g::AbelianOperator)
    isone(g.phase_denominator) && return true
    numerator = widemul(0, 0)
    @inbounds for i in eachindex(g.s)
        numerator += widemul(g.s[i] - 1, g.phase_steps[i])
    end
    iszero(mod(numerator, g.phase_denominator))
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    init!(g::AbelianOperator)

Reset the internal group-element counters of `g` to the identity element.
"""
function init!(g::AbelianOperator)
    for i in eachindex(g.s)
        g.s[i] = 1
    end
    g
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    _shallow_workspace(g::AbelianOperator)

Return a per-thread / per-call workspace that shares all of `g`'s read-only
data and only allocates a fresh odometer state `s`.

All fields of [`AbelianOperator`](@ref) except `s` are read-only on the hot
operator-application path. Sharing them avoids the expensive `deepcopy`
that would otherwise duplicate the `perm` / `c` / `benes` vectors-of-vectors
on every `mul!`/`mul`/`*` call for symmetry-reduced bases.
"""
@inline function _shallow_workspace(g::AbelianOperator)
    AbelianOperator(
        copy(g.s), g.g, g.c, g.phase_steps, g.phase_denominator,
        g.perm, g.inv, g.benes, g.inv_masks
    )
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    apply_perm!(dgt::Vector, perm::Vector{Int})

Apply a site permutation to a digit buffer in-place.
`perm[i] = j` means the value at site `i` moves to site `j`.
"""
function apply_perm!(dgt::Vector, perm::Vector{Int})
    tmp = copy(dgt)
    @inbounds for i in eachindex(perm)
        dgt[perm[i]] = tmp[i]
    end
    dgt
end

function apply_perm!(dgt::AbstractVector, perm::Vector{Int}, tmp::Vector)
    copyto!(tmp, dgt)
    @inbounds for i in eachindex(perm)
        dgt[perm[i]] = tmp[i]
    end
    dgt
end

"""
    apply_inv!(dgt::Vector, inv::BitVector, base::Integer)

Apply spin inversion (complement) to sites marked in `inv`.
"""
function apply_inv!(dgt::AbstractVector, inv::BitVector, base::Integer)
    bm1 = base - 1
    @inbounds for i in eachindex(inv)
        if inv[i]
            dgt[i] = bm1 - dgt[i]
        end
    end
    dgt
end

#-------------------------------------------------------------------------------------------------------------------------
"""
    (ag::AbelianOperator)(dgt, base)

Apply the next group action to `dgt` and advance the internal group state.

This mutates both `dgt` and the internal counters stored in `ag`.
"""
function (ag::AbelianOperator)(dgt::Vector, base::Integer)
    for i in eachindex(ag.s)
        apply_perm!(dgt, ag.perm[i])
        any(ag.inv[i]) && apply_inv!(dgt, ag.inv[i], base)
        (ag.s[i] = ag.s[i] + 1) > ag.g[i] ? (ag.s[i] = 1) : break
    end
    dgt
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    _apply_group_action!(dgt, ag, base, tmp)

Apply the next group action to `dgt` using pre-allocated `tmp` buffer,
advancing the internal odometer.
"""
function _apply_group_action!(dgt, ag::AbelianOperator, base, tmp)
    for i in eachindex(ag.s)
        apply_perm!(dgt, ag.perm[i], tmp)
        any(ag.inv[i]) && apply_inv!(dgt, ag.inv[i], base)
        (ag.s[i] = ag.s[i] + 1) > ag.g[i] ? (ag.s[i] = 1) : break
    end
    dgt
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    check_min(dgt, g::AbelianOperator; base=2)

Check whether `dgt` is the canonical representative of its full Abelian orbit.

Returns:
- `(true, n)` when `dgt` is canonical and has stabilizer size `n`,
- `(false, 0)` otherwise.

This helper is used during basis construction to decide whether a product state
should be stored as a representative.
"""
function check_min(dgt, g::AbelianOperator; base=2)
    check_min(dgt, g, similar(dgt); base)
end

function check_min(dgt, g::AbelianOperator, tmp; base=2, f=nothing)
    (isnothing(f) || f(dgt)) || return false, 0
    init!(g)
    I0 = index(dgt; base)
    N = 1
    for _ in 2:order(g)
        _apply_group_action!(dgt, g, base, tmp)
        In = index(dgt; base)
        if In < I0
            return false, 0
        elseif In == I0
            _phase_is_one(g) || return false, 0
            N += 1
        elseif !isnothing(f) && !f(dgt)
            return false, 0
        end
    end
    true, N
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    shift_canonical!(dgt, g::AbelianOperator; base=2)

Find the canonical representative of the Abelian orbit of `dgt` and record the
group element that maps the current state to that representative.

|d_tilde> = prod_j g_j^s_j |d>

Returns:
- `Im`: the representative index,
- `g`: the same operator with internal counters set to the canonicalizing group
  element.
"""
function shift_canonical!(dgt, g::AbelianOperator; base=2)
    init!(g)
    Im = index(dgt; base)
    _shift_canonical!(dgt, g, similar(dgt), Im; base)
end

function _shift_canonical!(dgt, g, tmp, Im; base)
    best_step = 0
    for step in 1:order(g)
        _apply_group_action!(dgt, g, base, tmp)
        In = index(dgt; base)
        if In < Im
            Im = In
            best_step = step
        end
    end
    _set_group_step!(g, best_step)
    Im, g
end


# Decode a linear orbit step into the mixed-radix generator counters.
@inline function _set_group_step!(g::AbelianOperator, step::Int)
    @inbounds for i in eachindex(g.s)
        step, digit = divrem(step, g.g[i])
        g.s[i] = digit + 1
    end
    g
end

#-------------------------------------------------------------------------------------------------------------------------
# Integer-state orbit search for base=2 with Benes networks
#-------------------------------------------------------------------------------------------------------------------------
"""
    _apply_generator_int(state::UInt64, g::AbelianOperator, gen_idx::Int, L::Int)

Apply generator `gen_idx` of an AbelianOperator to an integer state (0-based).
Uses Benes network if available, otherwise falls back to direct bit permutation.
Also applies spin inversion mask if present.
"""
@inline function _apply_generator_int(state::UInt64, g::AbelianOperator, gen_idx::Int, L::Int)
    bn = g.benes[gen_idx]
    if bn !== nothing
        rotation = bn.rotation
        if rotation >= 0
            mask = (UInt64(1) << L) - UInt64(1)
            state = ((state >> rotation) | (state << (L - rotation))) & mask
        else
            state = apply_benes(bn, state, L)
        end
    else
        state = apply_perm_int(state, g.perm[gen_idx], L)
    end
    state = state ⊻ g.inv_masks[gen_idx]
    state
end

"""
    check_min_int(state::UInt64, g::AbelianOperator, L::Int)

Integer-state version of `check_min` for base=2.
Operates on 0-indexed UInt64 states, avoiding digit buffer allocation.

Returns `(is_canonical::Bool, stabilizer_size::Int)`.
"""
function check_min_int(state::UInt64, g::AbelianOperator, L::Int, f=nothing, dgt=nothing)
    if !isnothing(f)
        change!(dgt, state + UInt64(1))
        f(dgt) || return false, 0
    end
    init!(g)
    s0 = state
    cur = s0
    N = 1
    for _ in 2:order(g)
        # Apply next group element (odometer increment)
        @inbounds for i in eachindex(g.s)
            cur = _apply_generator_int(cur, g, i, L)
            (g.s[i] = g.s[i] + 1) > g.g[i] ? (g.s[i] = 1) : break
        end
        if cur < s0
            return false, 0
        elseif cur == s0
            _phase_is_one(g) || return false, 0
            N += 1
        elseif !isnothing(f)
            change!(dgt, cur + UInt64(1))
            f(dgt) || return false, 0
        end
    end
    true, N
end

"""
    shift_canonical_int(state::UInt64, g::AbelianOperator, L::Int)

Integer-state version of `shift_canonical!` for base=2.
Operates on 0-indexed UInt64 states.

Returns `(min_state_1based::Int, g)` with `g.s` set to the canonicalizing element.
"""
function shift_canonical_int(state::UInt64, g::AbelianOperator, L::Int)
    init!(g)
    best = state
    best_step = 0
    cur = state
    for step in 1:order(g)
        @inbounds for i in eachindex(g.s)
            cur = _apply_generator_int(cur, g, i, L)
            (g.s[i] = g.s[i] + 1) > g.g[i] ? (g.s[i] = 1) : break
        end
        if cur < best
            best = cur
            best_step = step
        end
    end
    _set_group_step!(g, best_step)
    Int(best) + 1, g  # Return 1-based index
end

#-------------------------------------------------------------------------------------------------------------------------
# Gosper's Hack: enumerate integers with exactly N set bits
#-------------------------------------------------------------------------------------------------------------------------
# Historical internal entry point; all bases use the typed enumerator.
function _gosper_enumerate(L::Int, N::Int)
    L <= 62 || error("Gosper UInt64 enumeration stores Int indices and requires L <= 62, got L=$L")
    _binary_fixed_weight_indices(Int, L, N)
end

#-------------------------------------------------------------------------------------------------------------------------
# Abelian Basis
#-------------------------------------------------------------------------------------------------------------------------
"""
    AbelianBasis

Basis built from a collection of commuting discrete symmetries represented as
Abelian actions on digit strings.

This is the general symmetry-reduction backend used by the high-level
[`basis`](@ref) constructor when one or more symmetry quantum numbers such as
translation momentum, reflection parity, or spin-flip parity are requested.
"""
struct AbelianBasis{Ti <: Integer, Tg <: Number} <: AbstractPermuteBasis
    dgt::Vector{Ti}         # Digits
    I::Vector{Ti}           # Representing states
    R::Vector{Float64}      # Normalization
    G::AbelianOperator{Tg}  # Generator
    B::Ti                   # Base
end
order(b::AbelianBasis) = order(b.G)
eltype(::AbelianBasis{Ti, Tg}) where {Ti, Tg} = Tg <: Real ? Float64 : ComplexF64
#-------------------------------------------------------------------------------------------------------------------------
"""
    _has_all_benes(G::AbelianOperator)

Check if all generators have compiled Benes networks (required for integer path).
"""
_has_all_benes(G::AbelianOperator) = all(bn !== nothing for bn in G.benes)

function AbelianBasis(
    dtype::DataType=Int64;
    L::Integer, G::AbelianOperator, base::Integer=2, f=nothing,
    N::Union{Nothing, Integer}=nothing,
    alloc::Integer=1000, threaded::Bool=true
)
    _check_index_capacity(dtype, base, L)
    all(perm -> length(perm) == L, G.perm) || error("Symmetry generators must act on $L sites")
    if !isnothing(N)
        for inversion in G.inv
            any(inversion) || continue
            all(inversion) || error("Inverting only a subset of sites does not preserve a fixed-charge sector")
            2N == L * (base - 1) || error("Fixed charge N together with spin inversion requires half-filling (2N == L*(base-1))")
        end
    end

    # Keep user predicates separate from the charge constraint: the enumeration
    # already restricts the charge, and every orbit partner must satisfy f.
    base = convert(dtype, base)
    if isnothing(N)
        candidates = one(dtype):base^L
    elseif base == 2
        candidates = _binary_fixed_weight_indices(dtype, L, L - N)
    else
        I, R = _abelian_select_bounded(f, G, L, L * (base - 1) - N, base, alloc)
        return AbelianBasis(zeros(dtype, L), I, R, G, base)
    end

    if threaded && Threads.nthreads() > 1 && length(candidates) > 1000
        nt = Threads.nthreads()
        chunks = dividerange(length(candidates), nt)
        nI = Vector{Vector{dtype}}(undef, nt)
        nR = Vector{Vector{Float64}}(undef, nt)
        Threads.@threads for ti in 1:nt
            nI[ti], nR[ti] = _abelian_select(f, G, L, view(candidates, chunks[ti]), base, alloc)
        end
        I, R = vcat(nI...), vcat(nR...)
    else
        I, R = _abelian_select(f, G, L, candidates, base, alloc)
    end
    AbelianBasis(zeros(dtype, L), I, R, G, base)
end

function _abelian_select(f, G::AbelianOperator, L::Integer, candidates, base::T, alloc) where T <: Integer
    I, R = T[], Float64[]
    sizehint!(I, min(alloc, length(candidates)))
    sizehint!(R, min(alloc, length(candidates)))
    dgt = zeros(T, L)
    g = _shallow_workspace(G)
    groupsize = order(G)
    if base == 2 && L <= 62 && _has_all_benes(G)
        for i in candidates
            keep, stabilizer = check_min_int(UInt64(i - one(T)), g, Int(L), f, dgt)
            keep || continue
            push!(I, i)
            push!(R, sqrt(Float64(groupsize) * stabilizer))
        end
    else
        tmp = similar(dgt)
        for i in candidates
            change!(dgt, i; base)
            keep, stabilizer = check_min(dgt, g, tmp; base, f)
            keep || continue
            push!(I, i)
            push!(R, sqrt(Float64(groupsize) * stabilizer))
        end
    end
    I, R
end

function _abelian_select_bounded(f, G::AbelianOperator, L::Integer, target::Integer, base::T, alloc) where T <: Integer
    I, R = T[], Float64[]
    sizehint!(I, alloc)
    sizehint!(R, alloc)
    dgt = zeros(T, L)
    work, tmp = similar(dgt), similar(dgt)
    g = _shallow_workspace(G)
    groupsize = order(G)
    _foreach_bounded_digits(dgt, target, base) do d
        i = index(d; base)
        copyto!(work, d)
        keep, stabilizer = check_min(work, g, tmp; base, f)
        if keep
            push!(I, i)
            push!(R, sqrt(Float64(groupsize) * stabilizer))
        end
    end
    I, R
end
#-------------------------------------------------------------------------------------------------------------------------
@inline function _pure_rotation(G::AbelianOperator)
    length(G.g) == 1 || return -1
    bn = G.benes[1]
    !isnothing(bn) && iszero(G.inv_masks[1]) ? bn.rotation : -1
end

@inline function _abelian_index_workspace(B::AbelianBasis)
    (_shallow_workspace(B.G), similar(B.dgt))
end

"""
    index(B::AbelianBasis)

Interpret the current digit buffer as coordinates in the Abelian-reduced basis.

The returned coefficient includes both the stored normalization and the phase
associated with the group element that maps the current digits to the canonical
representative.
"""
function index(B::AbelianBasis, dgt::AbstractVector)
    index(B, dgt, _abelian_index_workspace(B))
end

function index(B::AbelianBasis, dgt::AbstractVector, G::AbelianOperator)
    index(B, dgt, (G, nothing))
end

function index(B::AbelianBasis, dgt::AbstractVector, workspace::Tuple{AbelianOperator, Union{Nothing, Vector}})
    G, tmp = workspace
    rotation = _pure_rotation(G)
    if rotation >= 0
        I0 = index(dgt; base=B.B)
        Im, step = _translation_canonical(I0, length(dgt), rotation, B.B, G.g[1])
        coeff = G.c[1][step + 1]
    elseif B.B == 2 && length(dgt) <= 62 && _has_all_benes(G)
        state = UInt64(index(dgt; base=UInt64(2)) - UInt64(1))
        Im, g = shift_canonical_int(state, G, length(dgt))
        coeff = phase(g)
    else
        init!(G)
        scratch = isnothing(tmp) ? similar(B.dgt) : tmp
        Im, g = _shift_canonical!(dgt, G, scratch, index(dgt; base=B.B); base=B.B)
        coeff = phase(g)
    end
    ind = binary_search(B.I, Im)
    iszero(ind) && return zero(eltype(B)), one(eltype(B.I))
    coeff * B.R[ind], ind
end
#-------------------------------------------------------------------------------------------------------------------------
export basis
"""
    basis(dtype::DataType=Int64; L, f=nothing, base=2, N=nothing, k=nothing, a=1, p=nothing, z=nothing, symmetries=nothing, allow_noncommuting_symmetries=false, threaded=base^L>3000)

High-level basis constructor for the common symmetry combinations supported by
EDKit.

Keywords:
- `L`: system size.
- `f`: optional predicate used to impose additional local constraints. A symmetry
  orbit is retained only when every member satisfies `f`.
- `base`: local Hilbert-space dimension.
- `N`: fixed U(1)-like charge sector.
- `k`: translation quantum number. The active right shift by `a` sites has
  eigenvalue `exp(-2πim*k/(L÷a))`, as in [`TranslationalBasis`](@ref).
- `a`: unit-cell length used together with `k`.
- `p`: reflection-parity eigenvalue +/-1.
- `z`: spin-flip eigenvalue +/-1.
- `symmetries`: vector of `(perm, q)` or `(perm, q, inv)` tuples for arbitrary
  generators. `perm` is a 1-indexed permutation array, `q` is the quantum number,
  and `inv` is an optional BitVector for spin inversion. The group order is
  auto-computed from the permutation period. This is the recommended entry point
  for 2D/3D lattice symmetries and other custom finite-lattice permutations.
- `allow_noncommuting_symmetries`: opt-in escape hatch for known compatible
  sectors of non-commuting custom generators. The default validates pairwise
  commutation.

Return value:
- `TensorBasis` if no symmetry or constraint is requested.
- `ProjectedBasis` if only `f` and/or `N` is requested.
- `AbelianBasis` when one or more discrete symmetries (`k`, `p`, `z`) are used.

Notes:
- `k` and `p` are only simultaneously valid in the symmetry-compatible momentum
  sectors handled by the underlying basis implementation.
- `N` and `z` are only compatible at half filling (`2N == L*(base-1)`).
- This is the most convenient user-facing entry point when you want to combine
  several commuting symmetries without manually choosing a concrete basis type.
- The generators supplied through `symmetries` must be valid permutations of
  `1:L`, have matching inversion-mask lengths, and commute pairwise unless
  `allow_noncommuting_symmetries=true` is passed.

Examples:
```julia
# 1D chain via convenience keywords
B1 = basis(; L=12, N=6, k=0, p=1)

# 2D rectangular lattice via explicit site permutations
Lx, Ly = 4, 3
sites = [(x, y) for y in 0:Ly-1 for x in 0:Lx-1]
T_x = [mod(x + 1, Lx) + Lx * y + 1 for (x, y) in sites]
T_y = [x + Lx * mod(y + 1, Ly) + 1 for (x, y) in sites]

B2 = basis(; L=Lx*Ly, N=(Lx*Ly)÷2, symmetries=[(T_x, 0), (T_y, 0)])
```
"""
function basis(
    dtype::DataType=Int64;
    L::Integer,
    f=nothing,
    base::Integer=2,
    N::Union{Nothing, Integer}=nothing,
    k::Union{Nothing, Integer}=nothing, a::Integer=1,
    p::Union{Nothing, Integer}=nothing,
    z::Union{Nothing, Integer}=nothing,
    symmetries=nothing,
    allow_noncommuting_symmetries::Bool=false,
    threaded::Bool=base^L>3000
)
    if !isnothing(symmetries) && (!isnothing(k) || !isnothing(p) || !isnothing(z))
        error("Cannot specify both `symmetries` and `k`/`p`/`z` keywords")
    end

    gs = AbelianOperator[]

    # Active translation sends the content of site i to i+a.
    if !isnothing(k)
        0 < a <= L && iszero(mod(L, a)) || error("Unit-cell length a=$a is incompatible with L=$L")
        len = L ÷ a
        k = mod(k, len)
        if !isnothing(p) && !(iszero(k) || 2k == len)
            error("Momentum $k is incompatible with reflection parity for translation order $len")
        end
        perm_t = [mod1(i + a, L) for i in 1:L]
        push!(gs, AbelianOperator(len, k, perm_t))
    end

    # Parity (reflection) symmetry: reverse!
    if !isnothing(p)
        p in (-1, 1) || error("Reflection parity p must be +1 or -1")
        perm_p = Vector{Int}(undef, L)
        for i in 1:L
            perm_p[i] = L - i + 1
        end
        push!(gs, AbelianOperator(L == 1 ? 1 : 2, isone(-p) ? 1 : 0, perm_p))
    end

    # Spin-flip symmetry
    if !isnothing(z)
        z in (-1, 1) || error("Spin-flip parity z must be +1 or -1")
        perm_z = collect(1:L)  # identity permutation
        inv_z = trues(L)       # invert all sites
        push!(gs, AbelianOperator(2, isone(-z) ? 1 : 0, perm_z; inv=inv_z))
    end

    # Custom symmetries: (perm, q) or (perm, q, inv)
    if !isnothing(symmetries)
        perms = Vector{Int}[]
        invs = BitVector[]
        qs = Int[]
        for sym in symmetries
            if length(sym) == 2
                prm, kk = sym
                prm_vec = Vector{Int}(prm)
                length(prm_vec) == L ||
                    error("Custom symmetry permutation length $(length(prm_vec)) does not match L=$L")
                _validate_perm(prm_vec, L)
                inv_bv = falses(length(prm_vec))
                push!(perms, prm_vec)
                push!(invs, inv_bv)
                push!(qs, kk)
            elseif length(sym) == 3
                prm, kk, inv_flag = sym
                prm_vec = Vector{Int}(prm)
                length(prm_vec) == L ||
                    error("Custom symmetry permutation length $(length(prm_vec)) does not match L=$L")
                _validate_perm(prm_vec, L)
                inv_bv = BitVector(inv_flag)
                _validate_inv(inv_bv, L)
                push!(perms, prm_vec)
                push!(invs, inv_bv)
                push!(qs, kk)
            else
                error("Custom symmetries must be (perm, q) or (perm, q, inv) tuples")
            end
        end

        allow_noncommuting_symmetries || _validate_commuting_generators!(perms, invs)
        for i in eachindex(perms)
            ord = _compute_period(perms[i], invs[i])
            push!(gs, AbelianOperator(ord, qs[i], perms[i]; inv=invs[i]))
        end
    end

    if isempty(gs)
        isnothing(f) && isnothing(N) && return TensorBasis(;L, base)
        return ProjectedBasis(dtype; L, f, N, base, threaded)
    else
        B = AbelianBasis(dtype; L, G=sum(gs), base, f, N, threaded)
        # Reflection acts as identity on a one-site lattice.
        L == 1 && p == -1 && (empty!(B.I); empty!(B.R))
        return B
    end
end
