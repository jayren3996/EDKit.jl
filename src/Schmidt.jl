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
- The singular values of the Schmidt matrix produced by [`schmidt`](@ref).
"""
ent_spec(v::AbstractVector, sites::AbstractVector{<:Integer}, b::AbstractBasis) =
    svdvals(schmidt(v, sites, b))

ent_spec(v::AbstractVector, sites::AbstractVector{<:Integer}, b::_ProjectedProductBasis) =
    _schmidt_values(v, sites, b, true)

_schmidt_values(v, sites, b, pad) = ent_spec(v, sites, b)

function _schmidt_values(v, sites, b::_ProjectedProductBasis, pad)
    # In a dilute product basis most rows and columns vanish. In denser
    # sectors the full matrix costs less than mapping every occupied entry.
    length(v) <= div(b.B^length(b), 16) || return svdvals(schmidt(v, sites, b))
    _check_schmidt_input(v, sites, b)
    other = setdiff(1:length(b), sites)
    dgt = similar(b.dgt)
    rows = Dict{eltype(dgt),Int}()
    cols = empty(rows)
    indices = map(eachindex(v)) do i
        change!(b, i, dgt)
        r = get!(rows, index(dgt, sites; base=b.B), length(rows) + 1)
        c = get!(cols, index(dgt, other; base=b.B), length(cols) + 1)
        CartesianIndex(r, c)
    end
    M = zeros(promote_type(eltype(v), eltype(b)), length(rows), length(cols))
    for (i, rc) in enumerate(indices)
        M[rc] = v[i]
    end
    values = svdvals(M)
    if pad
        n = length(values)
        resize!(values, b.B^min(length(sites), length(other)))
        fill!(view(values, n+1:length(values)), 0)
    end
    values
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
    s = _schmidt_values(v, Aind, b, false)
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
        # A product label has digits [left | A | right]; the column keeps [left | right].
        right_div, block_div = _radix_divisor(right), _radix_divisor(block)
        for i in eachindex(v)
            coeff = v[i]
            iszero(coeff) && continue
            _foreach_encoded(b, i, dgt, workspace) do state, amplitude
                high, r = divrem(Int(state), right_div)
                l, a = divrem(high, block_div)
                M[a + 1, l * right + r + 1] += coeff * amplitude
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
