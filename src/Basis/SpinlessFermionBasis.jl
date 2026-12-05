export SpinlessFermionBasis
"""
    SpinlessFermionBasis{T<:Integer}

Occupation-number basis for `L` spinless fermions, optionally restricted to
one or more particle-number sectors.

Internally identical to a `base=2` [`ProjectedBasis`](@ref): each digit `dgt[i]`
is `0` for an empty site and `1` for an occupied site. The distinct type
exists so that fermion-aware operator constructors (see
[`fermion`](@ref) and [`fermion_operator`](@ref)) can dispatch on it.
"""
struct SpinlessFermionBasis{T <: Integer} <: AbstractOnsiteBasis
    dgt::Vector{T}
    I::Vector{T}
    B::T
end

"""
    SpinlessFermionBasis(dtype::DataType=Int64; L, N=nothing, nf=nothing,
                        f=nothing, alloc=1000, threaded=true, small_N=true)

Construct a spinless-fermion occupation basis on `L` sites.

Arguments:
- `dtype` : Integer type for stored representatives.
- `L`     : Number of sites.
- `N`     : (Optional) particle-number sector. Either a single `Integer`
            (one sector) or an `AbstractVector{<:Integer}` (the union of
            several fixed-N sectors, with sorted representatives).
- `nf`    : (Optional) filling fraction. Equivalent to `N = nf * L`; errors
            if `nf * L` is not an integer or if combined with `N`.
- `f`     : (Optional) predicate `f(dgt) -> Bool` further restricting which
            occupation strings are kept.
- `alloc`, `threaded`, `small_N` : as in [`ProjectedBasis`](@ref). For multiple
            sectors, `small_N=true` chooses between direct enumeration and a
            single scan based on the number of candidate states. `small_N=false`
            requests a scan when the full space fits a machine index range.
"""
function SpinlessFermionBasis(dtype::DataType=Int64;
    L::Integer, N=nothing, nf::Union{Nothing, Real}=nothing, f=nothing,
    alloc::Integer=1000, threaded::Bool=true, small_N::Bool=true,
)
    _check_index_capacity(dtype, 2, L)
    base = convert(dtype, 2)
    if !isnothing(nf)
        isnothing(N) || error("Specify either N or nf, not both.")
        scaled = nf * L
        Nint = round(Int, scaled)
        # Tight tolerance: accepts float drift from rationals like 1/3 (≈2e-16
        # of slop on L*1/3) but rejects clearly non-integer fillings like
        # 0.5 + 1e-9. Use `nf = a // b` for exact rational fillings.
        isapprox(scaled, Nint; atol=1e-10) ||
            error("nf=$nf does not yield an integer particle number for L=$L (nf*L=$scaled).")
        N = Nint
    end

    if N isa Integer
        0 <= N <= L ||
            error("N=$N is out of range 0:$L for a $L-site spinless fermion basis.")
    elseif N isa AbstractVector
        isempty(N) && error("Multi-sector N must contain at least one particle number (got empty vector).")
        all(n -> n isa Integer && 0 <= n <= L, N) ||
            error("Every entry of N must be an integer in 0:$L (got $N).")
    end

    I = if N isa AbstractVector
        weights = unique!(sort!(Int[n for n in N]))
        _fermion_sector_indices(f, Int(L), weights, base, alloc, threaded, small_N)
    else
        # A fermion number counts occupied modes, the complement of the spin label.
        _product_indices(f, L, isnothing(N) ? nothing : L - N, base, alloc, threaded, small_N)
    end
    SpinlessFermionBasis(zeros(dtype, L), I, base)
end

function _fermion_sector_indices(f, L, weights, base::T, alloc, threaded, small_N) where T <: Integer
    if L < 8sizeof(Int) - 1
        maxnum = 1 << L
        count = sum(n -> binomial(L, n), weights)
        # Sparse sectors visit far fewer states with direct enumeration.
        if !small_N || count >= maxnum ÷ 4
            wanted = falses(L + 1)
            for n in weights
                wanted[n + 1] = true
            end
            nt = threaded ? min(Threads.nthreads(), maxnum) : 1
            hint = isnothing(f) ? cld(count, nt) : min(alloc, count)
            if nt == 1
                return _scan_fermion_sectors(f, L, 1:maxnum, wanted, base, hint)
            end
            ranges = dividerange(maxnum, nt)
            chunks = Vector{Vector{T}}(undef, nt)
            Threads.@threads for t in 1:nt
                rg = ranges[t]
                chunks[t] = _scan_fermion_sectors(f, L, rg, wanted, base, min(hint, length(rg)))
            end
            return reduce(vcat, chunks)
        end
    end
    sort!(reduce(vcat, [selectindex_N(f, L, L - n; base, alloc) for n in weights]))
end

function _scan_fermion_sectors(f, L, labels, wanted, base::T, hint) where T <: Integer
    indices = T[]
    sizehint!(indices, hint)
    dgt = isnothing(f) ? nothing : zeros(T, L)
    for i in labels
        @inbounds wanted[count_ones(i - 1) + 1] || continue
        if !isnothing(f)
            change!(dgt, i; base)
            f(dgt) || continue
        end
        push!(indices, i)
    end
    indices
end

copy(b::SpinlessFermionBasis) = SpinlessFermionBasis(deepcopy(b.dgt), b.I, b.B)

# `index(b::SpinlessFermionBasis, dgt; check)` and the 1-arg variant are
# inherited from the generic `index(b::AbstractOnsiteBasis, ...)` methods in
# AbstractBasis.jl.
