export AbstractBasis, content, base, index, change!
"""
    AbstractBasis

Abstract supertype for all basis objects used by EDKit.

Every concrete basis stores a mutable digit buffer `dgt` together with enough
metadata to move between three related descriptions of a many-body state:

- a concrete digit string such as `[0, 1, 0, 1]`,
- a representative index stored in the basis contents,
- and, for symmetry-reduced bases, the normalization or phase needed to recover
  the corresponding physical state.

The two most important operations on any basis are:

- [`index`](@ref): interpret the current `dgt` buffer as coordinates in the
  basis and return a coefficient/index pair,
- [`change!`](@ref): load the `i`th stored basis state into `dgt` and return
  its normalization.

This abstraction is what allows operator construction, matrix assembly,
entanglement calculations, and inter-basis maps to work with the same code
across full and symmetry-reduced Hilbert spaces.
"""
abstract type AbstractBasis end

"""
    AbstractOnsiteBasis

Abstract supertype for bases whose stored coordinates are ordinary product-state
coordinates without nontrivial orbit structure.

These bases behave like direct tensor-product Hilbert spaces:

- `content(b, i)` is just the integer encoding of the `i`th product state,
- `norm(b, i) == 1`,
- `order(b) == 1`,
- and `eltype(b)` can remain real/integer because no symmetry phase factors are
  introduced by the basis itself.

`TensorBasis` and `ProjectedBasis` are the main concrete subtypes. Many generic
algorithms use this supertype to detect the simpler "no orbit normalization"
path.
"""
abstract type AbstractOnsiteBasis <: AbstractBasis end

"""
    AbstractPermuteBasis

Abstract supertype for symmetry-reduced bases built from permutation orbits of
product states.

Concrete subtypes typically keep one canonical representative per orbit under a
group action such as translation, parity, or spin flip. Their `index` methods
therefore return both:

- the stored representative index,
- and the coefficient/phase relating the current `dgt` configuration to the
  normalized symmetry eigenstate.

This category is used throughout EDKit to dispatch onto algorithms that must
account for orbit lengths, phase conventions, or canonical representative
selection.
"""
abstract type AbstractPermuteBasis <: AbstractBasis end

"""
    AbstractTranslationalParityBasis

Abstract supertype for bases that simultaneously track translation structure
and a reflection-like symmetry sector.

This covers the parity-resolved momentum bases, such as
`TranslationParityBasis` and `TranslationFlipBasis`, where the representative
search and normalization rules are more intricate than in pure translation or
pure parity sectors. Generic Schmidt and basis-construction helpers dispatch on
this supertype when they need the specialized translational-parity logic.
"""
abstract type AbstractTranslationalParityBasis <: AbstractPermuteBasis end

#-------------------------------------------------------------------------------------------------------------------------
# Default function definitions
#-------------------------------------------------------------------------------------------------------------------------
"""
    content(b::AbstractBasis, i::Integer)

Return the stored representative label for the `i`th basis state.

For most symmetry-reduced bases this is not the full state vector itself, but an
integer encoding of the canonical representative digit string associated with
that basis element. For `TensorBasis`, this is simply the ordinary tensor-basis
index.
"""
content(b::AbstractBasis, i::Integer) = b.I[i]
#-------------------------------------------------------------------------------------------------------------------------
"""
    norm(b::AbstractBasis, i::Integer)

Return the normalization factor associated with the `i`th basis state.

For onsite bases this is `1`. For symmetry-reduced bases this typically stores
the orbit-size-dependent normalization needed to convert between canonical
representatives and normalized symmetry eigenstates.
"""
norm(b::AbstractBasis, i::Integer) = b.R[i]
norm(::AbstractOnsiteBasis, ::Integer) = 1
#-------------------------------------------------------------------------------------------------------------------------
"""
    eltype(b::AbstractBasis)

Return the coefficient type naturally associated with the basis.

For onsite bases this defaults to `Int64` because no symmetry phases appear. For
most reduced bases the default is `ComplexF64`, reflecting that basis vectors
may carry complex momentum or symmetry phases.

This is used heavily in type promotion for operators, matrix assembly, and
state-space maps.
"""
eltype(::AbstractBasis) = ComplexF64
eltype(::AbstractOnsiteBasis) = Int64
#-------------------------------------------------------------------------------------------------------------------------
"""
    length(b::AbstractBasis)

Return the number of sites encoded by the basis digit buffer `b.dgt`.

This is the physical system size `L`, not the Hilbert-space dimension.
"""
length(b::AbstractBasis) = length(b.dgt)
#-------------------------------------------------------------------------------------------------------------------------
"""
    size(b::AbstractBasis[, dim])

Return the matrix shape induced by the basis.

For ordinary state bases this is the Hilbert-space dimension on both axes. Some
derived bases, such as `DoubleBasis`, override this behavior to describe
rectangular maps.
"""
function size(b::AbstractBasis, dim::Integer)
    isone(dim) && return length(b.I)
    isequal(dim, 2) ? length(b.I) : 1
end
size(b::AbstractBasis) = (size(b, 1), size(b, 2))
#-------------------------------------------------------------------------------------------------------------------------
"""
    change!(b::AbstractBasis, i::Integer)

Load the `i`th basis state into `b.dgt` and return its normalization factor.

This is the inverse companion to [`index`](@ref) at the basis-object level:
`change!` goes from stored basis coordinates to the current working digit
representation, whereas `index` interprets the current digits in basis
coordinates.

The method mutates `b.dgt`.
"""
function change!(b::AbstractBasis, i::Integer)
    change!(b.dgt, content(b, i), base=b.B)
    norm(b, i)
end
"""
    change!(b::AbstractBasis, i::Integer, dgt::AbstractVector)

Thread-safe variant of [`change!`](@ref) that writes into the supplied digit
buffer `dgt` instead of `b.dgt`.

This allows multiple threads to work with the same basis simultaneously, each
using its own buffer.
"""
function change!(b::AbstractBasis, i::Integer, dgt::AbstractVector)
    change!(dgt, content(b, i), base=b.B)
    norm(b, i)
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    int_type(b::AbstractBasis)

Return the integer type used to store representative indices for the basis.

This matters for large Hilbert spaces where the canonical representative labels
may exceed the safe range of default machine integers.
"""
int_type(b::AbstractBasis) = eltype(b.I)
#-------------------------------------------------------------------------------------------------------------------------
"""
    index(b::AbstractBasis)

Read the basis-object's own working digit buffer `b.dgt`.

Concrete bases override the two-argument form `index(b, dgt)`; this generic
shim then handles the no-argument case uniformly. `TensorBasis` and the
projection-style bases override this directly because they have a different
return shape or accept a `check` keyword.
"""
index(b::AbstractBasis) = index(b, b.dgt)
#-------------------------------------------------------------------------------------------------------------------------
"""
    order(b::AbstractOnsiteBasis)

Return the orbit order associated with the basis.

For onsite bases there is no nontrivial symmetry orbit, so the order is `1`.
Reduced bases override this when they identify multiple product states into one
symmetry-adapted basis vector.
"""
order(b::AbstractOnsiteBasis) = 1
#-------------------------------------------------------------------------------------------------------------------------
# TensorBasis
#-------------------------------------------------------------------------------------------------------------------------
export TensorBasis
"""
    TensorBasis

Full tensor-product basis with no symmetry reduction.

The digit buffer `dgt` stores one local state label per site in base `B`. The
corresponding global index is computed by:

    I(i₁, i₂, ⋯, iₙ) = i₁ B^(n-1) + i₂ B^(n-2) + ⋯ + iₙ

`TensorBasis` is the reference basis against which more structured bases can be
understood. Many EDKit workflows do not need to build it explicitly, but it is
the conceptual full-space embedding used by maps, projections, and matrix
assembly.
"""
struct TensorBasis <: AbstractOnsiteBasis
    dgt::Vector{Int64}
    B::Int64
end

"""
    TensorBasis(; L, base=2)

Construct the full tensor-product basis on `L` sites with local base `base`.

Arguments:
- `L`: number of sites.
- `base`: local Hilbert-space dimension, for example `2` for spin-1/2 systems.

Returns:
- A fresh [`TensorBasis`](@ref) with a zero-initialized working digit buffer.
"""
function TensorBasis(;L::Integer, base::Integer=2)
    _check_index_capacity(Int64, base, L)
    dgt = zeros(Int64, L)
    B = Int64(base)
    TensorBasis(dgt, B)
end
#-------------------------------------------------------------------------------------------------------------------------
content(::TensorBasis, i::Integer) = i
norm(b::TensorBasis, ::Integer) = 1
eltype(::TensorBasis) = Int64
size(b::TensorBasis, i::Integer) = isone(i) || isequal(i, 2) ? b.B^length(b.dgt) : 1
size(b::TensorBasis) = (l=b.B^length(b.dgt); (l, l))
index(b::TensorBasis) = 1, index(b.dgt, base=b.B)
index(b::TensorBasis, dgt::AbstractVector) = 1, index(dgt, base=b.B)
int_type(::TensorBasis) = Int64
#-------------------------------------------------------------------------------------------------------------------------
"""
    copy(b::TensorBasis)

Return a copy of `b` with an independent digit buffer.

This matters because many algorithms mutate `dgt` while iterating over basis
states.
"""
function copy(b::TensorBasis) 
    TensorBasis(deepcopy(b.dgt), b.B)
end

#-------------------------------------------------------------------------------------------------------------------------
# Index functions
#-------------------------------------------------------------------------------------------------------------------------
"""
    index(dgt::AbstractVector{T}; base::Integer=2, dtype::DataType=T) where T <: Integer

Convert a full digit string into EDKit's 1-based integer index.

The mapping is:

    number = ∑ᵢ bits[i] * base^(L-i) + 1

Arguments:
- `dgt`: digit representation of a product state.
- `base`: local base used to interpret the digits.

Returns:
- The 1-based linear index corresponding to `dgt`.

Notes:
- This is the low-level indexing convention used throughout the package.
- The computation uses iterative polynomial evaluation rather than explicit
  powers for speed.
"""
# Mixed-radix index of a full digit string: big-endian over per-site dims
# `base[i]`. Used by MixedTensorBasis. The branch in `index` below is folded to a
# compile-time constant per keyword specialization, so the scalar path is
# unaffected.
@inline function _mixed_index(dgt::AbstractVector, base::AbstractVector)
    N = 0
    @inbounds for i in eachindex(dgt)
        N = N * Int(base[i]) + Int(dgt[i])
    end
    N + 1
end
@inline function index(dgt::AbstractVector{<:Integer}; base=2)
    base isa AbstractVector && return _mixed_index(dgt, base)
    N = zero(base)
    if base == 2
        @inbounds for i = 1:length(dgt)
            N = (N << 1) | dgt[i]
        end
    else
        @inbounds for i = 1:length(dgt)
            N *= base
            N += dgt[i]
        end
    end
    N + one(base)
end

#-------------------------------------------------------------------------------------------------------------------------
"""
    index(dgt::AbstractVector{T}, sites::AbstractVector{<:Integer}; base::Integer=2) where T <: Integer

Convert a subset of sites from a digit buffer into a 1-based local index.

Arguments:
- `dgt`: full digit buffer.
- `sites`: site positions to read, in the order they should appear in the local
  tensor product.
- `base`: local base used for interpretation.

Returns:
- The 1-based index of the subsystem specified by `sites`.

This is a central helper in local operator application, where a sparse local
matrix acts only on a selected subset of sites.
"""
# Mixed-radix index over a subset of sites, using each site's own dimension
# `base[i]`. `base` is the full per-site vector; `sites` selects and orders.
@inline function _mixed_index(dgt::AbstractVector, sites::AbstractVector{<:Integer}, base::AbstractVector)
    N = 0
    @inbounds for i in sites
        N = N * Int(base[i]) + Int(dgt[i])
    end
    N + 1
end
@inline function index(dgt::AbstractVector{<:Integer}, sites::AbstractVector{<:Integer}; base=2)
    base isa AbstractVector && return _mixed_index(dgt, sites, base)
    N = zero(base)
    if base == 2
        @inbounds for i in sites
            N = (N << 1) | dgt[i]
        end
    else
        @inbounds for i in sites
            N *= base
            N += dgt[i]
        end
    end
    N + one(base)
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    change!(dgt::AbstractVector{<:Integer}, ind::Integer; base::Integer=2)

Overwrite `dgt` with the product-state digits corresponding to `ind`.

Arguments:
- `dgt`: mutable digit buffer to overwrite.
- `ind`: 1-based product-state index.
- `base`: local base used for the decoding.

Returns:
- The mutated digit buffer `dgt`.

This is the inverse of `index(dgt; base=...)`.
"""
# Mixed-radix decode of a full index into per-site digits (inverse of
# `_mixed_index`).
@inline function _mixed_change!(dgt::AbstractVector, ind::Integer, base::AbstractVector)
    N = ind - oneunit(ind)
    @inbounds for i = length(dgt):-1:1
        N, r = divrem(N, Int(base[i]))
        dgt[i] = r
    end
    dgt
end
@inline function change!(dgt::AbstractVector{T}, ind::Integer; base=2) where T
    base isa AbstractVector && return _mixed_change!(dgt, ind, base)
    N = ind - oneunit(ind)
    if base == 2
        @inbounds for i = length(dgt):-1:1
            dgt[i] = N & oneunit(N)
            N >>= 1
        end
    else
        @inbounds for i = length(dgt):-1:1
            N, r = divrem(N, base)
            dgt[i] = r
        end
    end
    dgt
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    change!(dgt::AbstractVector{<:Integer}, sites::AbstractVector{<:Integer}, ind::Integer; base::Integer=2)

Overwrite only the selected entries of `dgt` with the subsystem digits encoded
by `ind`.

Arguments:
- `dgt`: mutable full-system digit buffer.
- `sites`: site positions to overwrite.
- `ind`: 1-based subsystem index.
- `base`: local base used for decoding.

Returns:
- The mutated digit buffer `dgt`.

This is the inverse of `index(dgt, sites; base=...)` and is heavily used
inside matrix-free operator application.
"""
# Mixed-radix decode into a subset of sites (inverse of the sites `_mixed_index`).
@inline function _mixed_change!(dgt::AbstractVector, sites::AbstractVector{<:Integer}, ind::Integer, base::AbstractVector)
    N = ind - 1
    @inbounds for k = length(sites):-1:1
        N, dgt[sites[k]] = divrem(N, Int(base[sites[k]]))
    end
end
@inline function change!(dgt::AbstractVector{T}, sites::AbstractVector{<:Integer}, ind::Integer; base=2) where T
    base isa AbstractVector && return _mixed_change!(dgt, sites, ind, base)
    N = ind - one(T)
    if base == 2
        @inbounds for i = length(sites):-1:1
            dgt[sites[i]] = N & one(T)
            N >>= 1
        end
    else
        @inbounds for i = length(sites):-1:1
            N, dgt[sites[i]] = divrem(N, base)
        end
    end
end

#-------------------------------------------------------------------------------------------------------------------------
# Julia's precomputed divisors preserve exact quotient and remainder values.
# Keep ordinary division available for index types without this optimization.
_radix_divisor(n::Integer) = n
if isdefined(Base, :BitInteger) && isdefined(Base, :MultiplicativeInverses) &&
        isdefined(Base.MultiplicativeInverses, :multiplicativeinverse)
    _radix_divisor(n::Base.BitInteger) = Base.MultiplicativeInverses.multiplicativeinverse(n)
end

# Integer-state helpers for orbit search (avoid circshift!/reverse! on digit arrays)
#-------------------------------------------------------------------------------------------------------------------------
"""
    _int_translate(state, pow_shift, base_shift)

Integer equivalent of `circshift!(dgt, A)` followed by `index(dgt)`.

Operates on a 0-based integer state.  `pow_shift = base^(L-A)` and
`base_shift = base^A` must be precomputed by the caller.
"""
@inline function _int_translate(state::T, pow_shift::T, base_shift::T) where T <: Integer
    tail = state % base_shift
    tail * pow_shift + state ÷ base_shift
end

"""
    _int_reverse(state, L, base)

Integer equivalent of reversing the digit order (parity/reflection).

Operates on a 0-based integer state.
"""
@inline function _int_reverse(state::T, L::Int, base::T) where T <: Integer
    if T <: Base.BitInteger && base == 2
        return bitreverse(state) >>> (8sizeof(T) - L)
    end
    r = zero(T)
    v = state
    @inbounds for _ in 1:L
        r = r * base + v % base
        v ÷= base
    end
    r
end

"""
    _int_spinflip(state, maxstate)

Integer equivalent of spin-flip (complement each digit: d → base-1-d).

Operates on a 0-based integer state.  `maxstate = base^L - 1`.
"""
@inline _int_spinflip(state::T, maxstate::T) where T <: Integer = maxstate - state

#-------------------------------------------------------------------------------------------------------------------------
# Generic helpers used by every reduced basis
#-------------------------------------------------------------------------------------------------------------------------
"""
    binary_search(list::AbstractVector{<:Integer}, i::Integer)

Return the position of `i` inside a sorted integer list, or `0` if it is absent.

This helper is used pervasively by reduced bases to locate canonical
representatives inside their stored index arrays without a linear scan.
"""
function binary_search(list::AbstractVector{<:Integer}, i::Integer)
    isempty(list) && return 0

    l::Int = 1
    r::Int = length(list)
    c::Int = (l + r) ÷ 2
    while true
        t = list[c]
        (i < t) ? (r = c - 1) : (i > t) ? (l = c + 1) : break
        (l > r) ? (c = 0; break) : (c = (l + r) ÷ 2)
    end
    c
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    index(b::AbstractOnsiteBasis, dgt::AbstractVector; check=false)

Generic onsite-basis lookup: read the digit string, then locate the matching
canonical index via `binary_search` over the stored representative
list `b.I`.

Concrete onsite bases (`ProjectedBasis`, `SpinlessFermionBasis`) inherit this
method; `TensorBasis` provides its own faster method that bypasses the search.
"""
function index(b::AbstractOnsiteBasis, dgt::AbstractVector; check::Bool=false)
    i = index(dgt, base=b.B)
    ind = binary_search(b.I, i)
    ind > 0 && return 1, ind
    check ? error("No such basis state.") : return zero(eltype(b)), one(ind)
end
index(b::AbstractOnsiteBasis; check::Bool=false) = index(b, b.dgt; check)
#-------------------------------------------------------------------------------------------------------------------------
"""
    _charge_predicate(f, num)

Combine an optional digit predicate `f` with a fixed-charge constraint
`sum(dgt) == num`. Used by every reduced-basis constructor that supports an
explicit `N` sector together with an optional user-supplied filter.
"""
@inline _charge_predicate(::Nothing, num::Integer) = x -> sum(x) == num
@inline _charge_predicate(f, num::Integer) = x -> (sum(x) == num && f(x))
#-------------------------------------------------------------------------------------------------------------------------
"""
    _check_index_capacity(dtype, base, L)

Error if a base-`base` system on `L` sites cannot be indexed in `dtype` without
overflow. The largest 1-based index is `base^L`; some bases also store
`base^L + 1`, so we require `base^L < typemax(dtype)`. Computed in `BigInt` so the
check itself never overflows.
"""
function _check_index_capacity(dtype::DataType, base::Integer, L::Integer)
    if dtype !== BigInt && big(base)^L >= typemax(dtype)
        error(
            "A base-$base system on $L sites needs 1-based indices up to $(big(base)^L), " *
            "which does not fit the index type $dtype (typemax = $(typemax(dtype))). " *
            "Construct the basis with a wider index dtype, e.g. Int128."
        )
    end
    nothing
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    _foreach_bounded_digits(body, dgt, target, base)

Call `body(dgt)` for every length-`length(dgt)` digit string with entries in
`0:base-1` summing to `target`. Generates only in-range strings (no filtering),
which is the fixed-charge enumeration for `base>2`.
"""
function _foreach_bounded_digits(body::F, dgt::AbstractVector, target::Integer, base::Integer) where F
    0 <= target <= length(dgt) * (base - 1) || return
    if isempty(dgt)
        iszero(target) && body(dgt)
        return
    end
    _rec_bounded_digits!(body, dgt, 1, target, base, length(dgt))
end
function _rec_bounded_digits!(body::F, dgt::AbstractVector, pos::Int, remaining::Integer, base::Integer, L::Int) where F
    if pos == L
        (0 <= remaining <= base - 1) || return
        @inbounds dgt[L] = remaining
        body(dgt)
        return
    end
    hi = min(base - 1, remaining)
    # Clamp the remaining capacity before subtracting to avoid unsigned underflow.
    lo = remaining - min(remaining, (L - pos) * (base - 1))
    for d in lo:hi
        @inbounds dgt[pos] = d
        _rec_bounded_digits!(body, dgt, pos + 1, remaining - d, base, L)
    end
    return
end
#-------------------------------------------------------------------------------------------------------------------------
"""
    _run_selectindexnorm(judge, L, N, base, alloc, threaded, small_N)

Construction-time helper used by every symmetry basis that returns a
representative list paired with a normalization list (`ParityBasis`,
`FlipBasis`, `ParityFlipBasis`, `TranslationalBasis`, `TranslationParityBasis`,
`TranslationFlipBasis`).

Picks among `selectindexnorm_N`, `selectindexnorm_threaded`, and
`selectindexnorm` according to whether a fixed-`N` shortcut is available and
whether threaded enumeration was requested.
"""
function _run_selectindexnorm(judge, L::Integer, N, base, alloc::Integer, threaded::Bool, small_N::Bool)
    if small_N && !isnothing(N)
        selectindexnorm_N(judge, L, N, base=base)
    elseif threaded
        selectindexnorm_threaded(judge, L, base=base, alloc=alloc)
    else
        selectindexnorm(judge, L, one(base):base^L, base=base, alloc=alloc)
    end
end
