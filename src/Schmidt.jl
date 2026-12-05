#-------------------------------------------------------------------------------------------------------------------------
"""
    SchmidtMatrix

Struct that is used to construct the Schmidt matrix:

`|Ψ⟩ = ∑ᵢⱼ Mᵢⱼ|ψᵢ⟩ ⊗ |ψⱼ⟩`

Fields:
- `M`: Schmidt matrix being accumulated.
- `A`: view onto subsystem-`A` digits inside the working basis buffer.
- `B`: view onto subsystem-`B` digits inside the working basis buffer.
- `B1`: basis used for subsystem `A`.
- `B2`: basis used for subsystem `B`.
"""
struct SchmidtMatrix{Tm <: Number, Ta <: SubArray, Tb <: SubArray, TB1 <: AbstractBasis, TB2 <: AbstractBasis, Td1 <: AbstractVector, Td2 <: AbstractVector, Tp1, Tp2}
    M::Matrix{Tm}
    A::Ta
    B::Tb
    B1::TB1
    B2::TB2
    dgt1::Td1
    dgt2::Td2
    projection1::Tp1
    projection2::Tp2
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    schmidtmatrix(T, b::AbstractBasis, Ainds::AbstractVector)

Construct the mutable bookkeeping object used to assemble a Schmidt matrix.

Arguments:
- `T`: element type of the matrix entries.
- `b`: full-system basis whose digit buffer will be partitioned.
- `Ainds`: site indices belonging to subsystem `A`.
- `B1`, `B2`: optional subsystem bases; when omitted, tensor-product bases are
  used.

Returns:
- A [`SchmidtMatrix`](@ref) whose matrix `M` is initialized to zeros.
"""
# Default subsystem basis for the Schmidt bipartition: a uniform `TensorBasis`
# for scalar-base bases, a `MixedTensorBasis` carrying the per-site dimensions of
# the selected sites for a mixed-dimension basis.
_schmidt_subbasis(b::AbstractBasis, sites) = TensorBasis(L=length(sites), base=b.B)
_schmidt_subbasis(b::MixedTensorBasis, sites) =
    isempty(sites) ? TensorBasis(L=0) : MixedTensorBasis(dims=b.B[sites])

_cut_dims(base::Integer, sites) = base
_cut_dims(base::AbstractVector, sites) = base[sites]

function _checked_subbasis(sub::AbstractBasis, b::AbstractBasis, sites)
    length(sub) == length(sites) ||
        throw(ArgumentError("Schmidt subsystem basis has the wrong number of sites."))
    isempty(sites) || _same_local_dims(sub.B, _cut_dims(b.B, sites)) ||
        throw(ArgumentError("Schmidt subsystem basis has the wrong local dimensions."))
    sub
end

function _check_schmidt_input(v, Ainds, b)
    Base.require_one_based_indexing(v)
    length(v) == size(b, 1) ||
        throw(DimensionMismatch("Expected a vector of length $(size(b, 1)); got $(length(v))."))
    all(i -> 1 <= i <= length(b), Ainds) ||
        throw(ArgumentError("Schmidt subsystem sites must belong to 1:$(length(b))."))
    allunique(Ainds) || throw(ArgumentError("Schmidt subsystem sites must be distinct."))
    nothing
end

function schmidtmatrix(
    T::DataType, b::AbstractBasis, Ainds::AbstractVector{Ta},
    B1=nothing, B2=nothing;
    dgt::AbstractVector=b.dgt
) where Ta <: Integer
    Binds = [i for i in 1:length(b) if i ∉ Ainds]
    B1 = isnothing(B1) ? _schmidt_subbasis(b, Ainds) : _checked_subbasis(B1, b, Ainds)
    B2 = isnothing(B2) ? _schmidt_subbasis(b, Binds) : _checked_subbasis(B2, b, Binds)
    M = zeros(promote_type(T, eltype(B1), eltype(B2)), size(B1, 1), size(B2, 1))
    dgt1 = similar(B1.dgt)
    dgt2 = similar(B2.dgt)
    SchmidtMatrix(M, view(dgt, Ainds), view(dgt, Binds), B1, B2, dgt1, dgt2,
        _projection_workspace(B1), _projection_workspace(B2))
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    addto!(S::SchmidtMatrix, val)

Accumulate a contribution `val` into the Schmidt matrix entry selected by the
current subsystem digits stored in `S.A` and `S.B`.
"""
function addto!(S::SchmidtMatrix, val::Number)
    S.dgt1 .= S.A
    S.dgt2 .= S.B
    ca, ia = _projected_amplitude(S.B1, S.dgt1, S.projection1)
    iszero(ca) && return nothing
    cb, ib = _projected_amplitude(S.B2, S.dgt2, S.projection2)
    iszero(cb) && return nothing
    S.M[ia, ib] += ca * cb * val
    nothing
end

#-------------------------------------------------------------------------------------------------------------------------
# Entanglement Entropy
#-------------------------------------------------------------------------------------------------------------------------
"""
ent_spec(v::AbstractVector, Aind::AbstractVector{<:Integer}, b::AbstractBasis)

Compute the Schmidt singular values of a state across a bipartition.

Returns:
- The singular values of the Schmidt matrix produced by [`schmidt`](@ref),
  in descending order, including the full zero multiplicity.
"""
ent_spec(v::AbstractVector, sites::AbstractVector{<:Integer}, b::AbstractBasis) =
    svdvals(schmidt(v, sites, b))

const _ChargeSchmidtBasis = Union{_ProjectedProductBasis,TranslationOrbitBasis,DiscreteOrbitBasis,AbelianBasis}

ent_spec(v::AbstractVector, sites::AbstractVector{<:Integer}, b::_ChargeSchmidtBasis) =
    _schmidt_values(v, sites, b, true)

_schmidt_values(v, sites, b, pad, cutoff=0) = ent_spec(v, sites, b)

function _schmidt_values(v, sites, b::_ChargeSchmidtBasis, pad, cutoff=0)
    _check_schmidt_input(v, sites, b)
    T = promote_type(Int, eltype(v), eltype(b))
    if b isa _ProjectedProductBasis
        dilute = length(v) <= div(b.B^length(b), 16)
        if b.B == 2
            values = _binary_projected_schmidt_values(T, v, sites, b, pad, cutoff, dilute)
            isnothing(values) || return values
        end
        dilute && return _compact_schmidt_values(T, v, sites, b, pad)
    end
    # A state in a dense multicharge basis may still have single-charge support.
    if T <: LinearAlgebra.BlasFloat && min(length(sites), length(b) - length(sites)) > 1
        values = _charge_schmidt_values(T, v, sites, b, pad || cutoff < 0)
        isnothing(values) || return values
    end
    svdvals(schmidt(v, sites, b))
end

function _binary_projected_schmidt_values(T, v, sites, b, pad, cutoff, dilute)
    na = length(sites)
    nb = length(b) - na
    full = pad || (!dilute && cutoff < 0)

    if T <: LinearAlgebra.BlasFloat && !isempty(v)
        total = count_ones(first(b.I) - one(b.B))
        # Every stored configuration matters for the compact zero count.
        if all(i -> count_ones(i - one(b.B)) == total, b.I)
            # The complete sector has length(v) block entries by Vandermonde's
            # identity. Each rank table must also fit within that bound.
            if min(na, nb) > 1 && (length(v) >> max(na, nb)) > 0 &&
                    binomial(big(length(b)), total) == length(v)
                # For a complete sector the occupied row and column counts are
                # the rank-table counts of the charges that can participate.
                compact_zeros = dilute && cutoff < 0
                return _charge_schmidt_values(T, v, sites, b, full, total; compact_zeros)
            end
            lo, hi = max(0, total - nb), min(na, total)
            split = _binary_cut_labels(b, sites)
            group = a -> count_ones(a) - lo + 1
            values, compact = _compact_schmidt_blocks(T, v, b, split, group, hi - lo + 1)
            full && return _pad_schmidt_values!(values, _full_dimension(b.B, min(na, nb)))
            cutoff < 0 && return _pad_schmidt_values!(values, compact)
            return values
        end
    end
    nothing
end

function _binary_cut_labels(b, sites)
    # Keep the original bit positions. Reordering the sites only permutes the
    # Schmidt coordinates and has no effect on the singular values.
    mask = zero(b.B)
    for site in sites
        mask |= one(b.B) << (length(b) - site)
    end
    let mask = mask
        state -> (state & mask, state & ~mask)
    end
end

function _compact_schmidt_values(T, v, sites, b, pad)
    split = if b.B == 2
        _binary_cut_labels(b, sites)
    else
        other = setdiff(1:length(b), sites)
        digits = similar(b.dgt)
        state -> begin
            change!(digits, state + one(state); base=b.B)
            index(digits, sites; base=b.B), index(digits, other; base=b.B)
        end
    end
    values, _ = _compact_schmidt_blocks(T, v, b, split, _ -> 1, 1)
    pad && _pad_schmidt_values!(values, _full_dimension(b.B, min(length(sites), length(b) - length(sites))))
    values
end

function _compact_schmidt_blocks(T, v, b, split::F, group::G, groups) where {F,G}
    rows = [Dict{typeof(b.B),Int}() for _ in 1:groups]
    cols = [empty(row) for row in rows]
    indices = Vector{CartesianIndex{3}}(undef, length(v))
    for i in eachindex(v)
        a, c = split(content(b, i) - one(b.B))
        q = group(a)
        r = get!(rows[q], a, length(rows[q]) + 1)
        s = get!(cols[q], c, length(cols[q]) + 1)
        indices[i] = CartesianIndex(r, s, q)
    end
    blocks = [zeros(T, length(as), length(bs)) for (as, bs) in zip(rows, cols)]
    for (i, rcq) in enumerate(indices)
        r, c, q = Tuple(rcq)
        blocks[q][r, c] = v[i]
    end
    values = T <: LinearAlgebra.BlasFloat ? _schmidt_block_values!(blocks) : svdvals(only(blocks))
    values, min(sum(length, rows), sum(length, cols))
end

function _pad_schmidt_values!(values, len)
    n = length(values)
    n == len && return values
    resize!(values, len)
    fill!(view(values, n+1:len), 0)
    values
end

# Rank each subsystem product label among labels with the same digit sum.
function _charge_ranks(base, dim, maxcharge)
    charge = zeros(Int, dim)
    rank = Vector{Int}(undef, dim)
    sizes = zeros(Int, maxcharge + 1)
    divisor = _radix_divisor(base)
    for code in 0:dim-1
        high, digit = divrem(code, divisor)
        q = charge[high + 1] + digit
        charge[code + 1] = q
        rank[code + 1] = (sizes[q + 1] += 1)
    end
    charge, rank, sizes
end

function _charge_schmidt_values(T, v, sites, b, pad)
    i = findfirst(!iszero, v)
    if isnothing(i)
        n = pad ? _full_dimension(b.B, min(length(sites), length(b) - length(sites))) : 0
        return zeros(real(T), n)
    end
    total = _fixed_schmidt_charge(v, b, i)
    isnothing(total) && return nothing
    _charge_schmidt_values(T, v, sites, b, pad, total)
end

function _charge_schmidt_values(T, v, sites, b, pad, total; compact_zeros=false)
    base = Int(b.B)
    other = setdiff(1:length(b), sites)
    split = _charge_cut_indices(b, sites, other)
    a_max, b_max = (base - 1) .* (length(sites), length(other))
    aq, ar, as = _charge_ranks(base, _cut_dimension(b, sites), a_max)
    _, br, bs = _charge_ranks(base, _cut_dimension(b, other), b_max)
    lo, hi = max(0, total - b_max), min(a_max, total)
    blocks = [zeros(T, as[q + 1], bs[total - q + 1]) for q in lo:hi]
    _fill_charge_blocks!(blocks, split, v, b, aq, ar, br, lo)

    values = _schmidt_block_values!(blocks)
    if pad
        _pad_schmidt_values!(values, _full_dimension(b.B, min(length(sites), length(other))))
    elseif compact_zeros
        n = min(sum(q -> as[q + 1], lo:hi), sum(q -> bs[total - q + 1], lo:hi))
        _pad_schmidt_values!(values, n)
    end
    values
end

function _schmidt_block_values!(blocks::Vector{Matrix{T}}) where {T}
    length(blocks) == 1 && return svdvals!(only(blocks))
    values = real(T)[]
    for block in blocks
        append!(values, svdvals!(block))
    end
    sort!(values; rev=true)
    values
end

function _fixed_schmidt_charge(v, b, i)
    divisor = _radix_divisor(b.B)
    charge = b.B == 2 ? count_ones : state -> begin
        code = convert(typeof(b.B), state)
        q = 0
        while !iszero(code)
            code, digit = divrem(code, divisor)
            q += Int(digit)
        end
        q
    end
    _fixed_schmidt_charge(v, b, i, charge)
end

function _fixed_schmidt_charge(v, b, i, charge::F) where {F}
    total = charge(content(b, i) - one(b.B))
    dgt, workspace = _orbit_workspace(b)
    fixed = Ref(true)
    for j in eachindex(v)
        # Use exact support and check the whole orbit, since a symmetry can
        # change the charge of its representative.
        iszero(v[j]) && continue
        _foreach_encoded(b, j, dgt, workspace) do state, _
            fixed[] &= charge(state) == total
        end
        fixed[] || return nothing
    end
    total
end

function _charge_cut_indices(b, sites, other)
    if _is_contiguous_site_block(sites)
        right = b.B^(length(b) - last(sites))
        return _contiguous_cut_indices(b.B^length(sites), right)
    end
    digits = similar(b.dgt)
    return state -> begin
        change!(digits, state + one(state); base=b.B)
        Int(index(digits, sites; base=b.B)), Int(index(digits, other; base=b.B))
    end
end

function _contiguous_cut_indices(block, right)
    rd, ad = _radix_divisor(right), _radix_divisor(block)
    # A product label has digits [left | A | right]; the column keeps [left | right].
    state -> begin
        high, r = divrem(convert(typeof(right), state), rd)
        l, a = divrem(high, ad)
        Int(a) + 1, Int(l * right + r) + 1
    end
end

function _fill_charge_blocks!(blocks, split::F, v, b, aq, ar, br, lo) where {F}
    dgt, workspace = _orbit_workspace(b)
    for i in eachindex(v)
        coeff = v[i]
        iszero(coeff) && continue
        _foreach_encoded(b, i, dgt, workspace) do state, amplitude
            a, c = split(state)
            blocks[aq[a] - lo + 1][ar[a], br[c]] += coeff * amplitude
        end
    end
    nothing
end
#-------------------------------------------------------------------------------------------------------------------------
"""
entropy(s::AbstractVector{<:Real}; α::Real=1, cutoff::Real=1e-20)

Compute the entropy of Schmidt probabilities (squared singular values). Only
probabilities above `cutoff` contribute. For orders other than one the
retained probabilities are normalized. Infinite orders give the extrema of
the retained surprisal, `-log(p)`.
"""
function entropy(s::AbstractVector{<:Real}; α::Real=1, cutoff::Real=1e-20)
    if isone(α)
        shannon_entropy(s, cutoff=cutoff)
    elseif iszero(α)
        renyi_zero_entropy(s, cutoff=cutoff)
    else
        renyi_entropy(s, α, cutoff=cutoff)
    end
end
#-------------------------------------------------------------------------------------------------------------------------
"""
Compute the Shannon/von Neumann entropy of a probability vector.
"""
function shannon_entropy(s::AbstractVector{<:Real}; cutoff::Real=1e-20)
    ent = 0.0
    for si in s
        si > cutoff || continue
        ent -= si * log(si)
    end
    ent
end
#-------------------------------------------------------------------------------------------------------------------------
"""
Compute Renyi-0 entropy, that is, the log-support size.
"""
function renyi_zero_entropy(s::AbstractVector{<:Real}; cutoff::Real=1e-20)
    log(max(1, count(>(cutoff), s)))
end
#-------------------------------------------------------------------------------------------------------------------------
"""
Compute the Renyi entropy of order `α` for a probability vector `s`.
"""
function renyi_entropy(s::AbstractVector{<:Real}, α::Real; cutoff::Real=1e-20)
    isone(α) && return shannon_entropy(s; cutoff)
    peak = maximum(x -> x > cutoff ? x : zero(x), s; init=0.0)
    iszero(peak) && return 0.0
    weight = sum(x -> x > cutoff ? x / peak : zero(peak), s)
    anchor = α < 0 ? minimum(x for x in s if x > cutoff) : peak
    log_anchor = log(anchor) - log(peak) - log(weight)
    isinf(α) && return -log_anchor

    δ = α < 0 ? float(α) - 1 : α - 1
    if abs(δ) < 1/8
        # Σp^(1+δ) = 1 + Σ p*expm1(δ log p), including for δ close to zero.
        shift = zero(weight)
        for x in s
            x > cutoff || continue
            p = (x / peak) / weight
            iszero(p) || (shift += p * expm1(δ * log(p)))
        end
        return -log1p(shift) / δ
    end
    # Factor out the largest powered weight before exponentiating.
    terms = sum(exp(α * (log(x) - log(anchor))) for x in s if x > cutoff)
    -(α / δ) * log_anchor - log(terms) / δ
end
#-------------------------------------------------------------------------------------------------------------------------
export ent_S
"""
ent_S(v::AbstractVector, Aind::AbstractVector{<:Integer}, b::AbstractBasis; α::Real=1, cutoff::Real=1e-20)

Compute the bipartite entanglement entropy of a state represented in basis `b`.

The singular values returned by [`ent_spec`](@ref) are squared into Schmidt
probabilities before being passed to [`entropy`](@ref).
"""
function ent_S(v::AbstractVector, Aind::AbstractVector{<:Integer}, b::AbstractBasis; α::Real=1, cutoff::Real=1e-20)
    s = _schmidt_values(v, Aind, b, false, cutoff)
    entropy(abs2.(s); α, cutoff)
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    ent_S(v, Aind, L; α=1, cutoff=1e-20)

Convenience overload that infers a `TensorBasis` from the vector length and
system size `L`.
"""
function ent_S(v::AbstractVector, Aind::AbstractVector{<:Integer}, L::Integer; α::Real=1, cutoff::Real=1e-20)
    b = TensorBasis(L=L, base=round(Int, length(v)^(1/L)))
    ent_S(v, Aind, b; α, cutoff)
end
#-------------------------------------------------------------------------------------------------------------------------
export rdm
"""
    rdm(v, Ainds, b::AbstractBasis; B1=nothing, B2=nothing)
    rdm(v, Ainds, L::Integer; B1=nothing, B2=nothing)

Reduced density matrix of subsystem `A` for the state `v` represented in basis
`b`.

Writing the Schmidt decomposition `|v⟩ = Sᵢⱼ |Aᵢ⟩|Bⱼ⟩` (see [`schmidt`](@ref)),
the subsystem-`A` reduced density matrix is `ρ_A = S S†`. It is Hermitian,
positive semidefinite, and has unit trace for a normalized `v` with the default
subsystem bases. Custom subsystem bases give a projected block whose trace is
the weight retained by the two projections.

Arguments:
- `v`     : state vector in basis `b`.
- `Ainds` : site indices of subsystem `A`; the rest form subsystem `B`.
- `b`/`L` : the basis, or a system size `L` from which a [`TensorBasis`](@ref) is inferred.
- `B1`,`B2` : optional subsystem bases forwarded to [`schmidt`](@ref).

By default the matrix is expressed in subsystem `A`'s full tensor-product basis.
If `B1` is supplied, its coordinates are used for subsystem `A`.

See also [`ent_S`](@ref), [`mutual_information`](@ref).
"""
function rdm(v::AbstractVector, Ainds::AbstractVector{<:Integer}, b::AbstractBasis; B1=nothing, B2=nothing)
    S = schmidt(v, Ainds, b; B1, B2)
    S * S'
end
function rdm(v::AbstractVector, Ainds::AbstractVector{<:Integer}, L::Integer; B1=nothing, B2=nothing)
    b = TensorBasis(L=L, base=round(Int, length(v)^(1/L)))
    rdm(v, Ainds, b; B1, B2)
end
#-------------------------------------------------------------------------------------------------------------------------
export mutual_information
"""
    mutual_information(v, Ainds, Cinds, b::AbstractBasis; α=1, cutoff=1e-20)
    mutual_information(v, Ainds, Cinds, L::Integer; α=1, cutoff=1e-20)

Quantum mutual information

    I(A:C) = S(A) + S(C) − S(A∪C)

between two **disjoint** subsystems `A` and `C` (which need not be
complementary), where `S(·)` is the entanglement entropy [`ent_S`](@ref) of the
indicated region. `α` selects the Rényi index and `cutoff` the Schmidt-value
floor, both forwarded to `ent_S`.

For a pure state and `C = Ā` (the complement of `A`), this reduces to
`I(A:Ā) = 2 S(A)`. An `ArgumentError` is thrown if `A` and `C` overlap.

See also [`rdm`](@ref), [`ent_S`](@ref).
"""
function mutual_information(
    v::AbstractVector, Ainds::AbstractVector{<:Integer}, Cinds::AbstractVector{<:Integer},
    b::AbstractBasis; α::Real=1, cutoff::Real=1e-20
)
    A = sort(collect(Ainds))
    C = sort(collect(Cinds))
    overlap = intersect(A, C)
    isempty(overlap) || throw(ArgumentError("mutual_information requires disjoint subsystems; sites $overlap appear in both."))
    AC = sort(vcat(A, C))
    ent_S(v, A, b; α, cutoff) + ent_S(v, C, b; α, cutoff) - ent_S(v, AC, b; α, cutoff)
end
function mutual_information(
    v::AbstractVector, Ainds::AbstractVector{<:Integer}, Cinds::AbstractVector{<:Integer},
    L::Integer; α::Real=1, cutoff::Real=1e-20
)
    b = TensorBasis(L=L, base=round(Int, length(v)^(1/L)))
    mutual_information(v, Ainds, Cinds, b; α, cutoff)
end

#-------------------------------------------------------------------------------------------------------------------------
# Specific Bases
#-------------------------------------------------------------------------------------------------------------------------
"""
    schmidt(v::AbstractVector, Ainds::AbstractVector{<:Integer}, b::AbstractBasis; B1=nothing, B2=nothing)

Construct the bipartite coefficient matrix of `v`, represented in basis `b`.
The order of `Ainds` defines the product basis for subsystem `A`. Its
complement, in ascending site order, defines subsystem `B`.

Subsystems use their full tensor-product bases by default, including the
one-dimensional basis of an empty subsystem. With optional subsystem bases
`B1` and `B2`, the result is the projected block
`E_A' * S_full * conj(E_B)`, where `E_A` and `E_B` are their physical
embeddings. The block retains its physical weight without renormalization.
"""
function schmidt(v::AbstractVector, Ainds::AbstractVector{<:Integer}, b::AbstractBasis; B1=nothing, B2=nothing)
    _check_schmidt_input(v, Ainds, b)
    if isnothing(B1) && isnothing(B2) && _is_contiguous_site_block(Ainds)
        left, block, right = _schmidt_block_dims(b, Ainds)
        M = zeros(promote_type(Int, eltype(v), eltype(b)), block, Base.checked_mul(left, right))
        dgt, workspace = _orbit_workspace(b)
        split = _contiguous_cut_indices(block, right)
        for i in eachindex(v)
            coeff = v[i]
            iszero(coeff) && continue
            _foreach_encoded(b, i, dgt, workspace) do state, amplitude
                a, c = split(state)
                M[a, c] += coeff * amplitude
            end
        end
        return M
    end
    _orbit_schmidt(v, Ainds, b, B1, B2)
end

function _orbit_schmidt(v::AbstractVector, Ainds::AbstractVector{<:Integer}, b::AbstractBasis, B1, B2)
    dgt, workspace = _orbit_workspace(b)
    T = promote_type(eltype(v), eltype(b))
    S = schmidtmatrix(T, b, Ainds, B1, B2; dgt)
    for i in eachindex(v)
        coeff = v[i]
        iszero(coeff) && continue
        _foreach_orbit(b, i, dgt, workspace) do _, amplitude
            addto!(S, coeff * amplitude)
        end
    end
    S.M
end
#-------------------------------------------------------------------------------------------------------------------------
"""
Schmidt decomposition for full uniform or mixed tensor-product bases.

When the subsystem bases are the default tensor-product bases, this reshapes the
state vector into the full product tensor and permutes axes into `(A, B)` order
instead of iterating over product states. Custom `B1` or `B2` arguments keep the
generic onsite assembly path.
"""
function schmidt(v::AbstractVector, Ainds::AbstractVector{<:Integer}, b::Union{TensorBasis,MixedTensorBasis}; B1=nothing, B2=nothing)
    _check_schmidt_input(v, Ainds, b)
    if !isnothing(B1) || !isnothing(B2)
        return _orbit_schmidt(v, Ainds, b, B1, B2)
    end

    L = length(b)
    # MixedTensorBasis previously used the general projection accumulator.
    if b isa MixedTensorBasis
        T = promote_type(eltype(v), eltype(b))
        eltype(v) === T || (v = collect(T, v))
    end
    if _is_contiguous_site_block(Ainds)
        left, block, right = _schmidt_block_dims(b, Ainds)
        isone(left) && return permutedims(reshape(v, right, block))
        isone(right) && return reshape(copy(v), block, left)
        tensor = reshape(v, right, block, left)
        return reshape(permutedims(tensor, (2, 1, 3)), block, left * right)
    end

    Binds = [i for i in 1:L if !in(i, Ainds)]
    site_to_dim(site) = L - site + 1
    perm = vcat(site_to_dim.(reverse(Ainds)), site_to_dim.(reverse(Binds)))
    dims = b isa TensorBasis ? ntuple(_ -> b.B, L) : Tuple(Iterators.reverse(b.B))
    tensor = reshape(v, dims)
    reshape(permutedims(tensor, perm), _cut_dimension(b, Ainds), _cut_dimension(b, Binds))
end

_cut_dimension(b::TensorBasis, sites) = b.B^length(sites)
_cut_dimension(b::AbstractBasis, sites) = b.B isa Integer ? _full_dimension(b.B, length(sites)) :
    prod(i -> b.B[i], sites; init=1)

function _schmidt_block_dims(b, sites)
    first_site = isempty(sites) ? 1 : first(sites)
    last_site = isempty(sites) ? 0 : last(sites)
    (_cut_dimension(b, 1:first_site-1), _cut_dimension(b, sites),
     _cut_dimension(b, last_site+1:length(b)))
end

function _is_contiguous_site_block(Ainds::AbstractVector{<:Integer})
    isempty(Ainds) && return true
    start = first(Ainds)
    for (offset, site) in enumerate(Ainds)
        site == start + offset - 1 || return false
    end
    true
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    spinflip(v::AbstractVector{<:Integer}, base::Integer)

Flip spins Sz on each site.
"""
function spinflip(v::AbstractVector{<:Integer}, base::Integer)
    vf = Vector{eltype(v)}(undef, length(v))
    base -= 1
    for i = 1:length(vf)
        vf[i] = base - v[i]
    end
    vf
end

"""
    spinflip!(v::AbstractVector{<:Integer}, base::Integer)

In-place version of [`spinflip`](@ref).
"""
function spinflip!(v::AbstractVector{<:Integer}, base::Integer)
    base -= 1
    for i in eachindex(v)
        v[i] = base - v[i]
    end
    v
end
