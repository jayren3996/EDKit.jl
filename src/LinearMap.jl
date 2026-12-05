# An index coefficient is a bra amplitude multiplied by the group order.
# Onsite states have order one and need no rescaling.
index_nocheck(b::AbstractBasis) = index(b)
index_nocheck(b::AbstractBasis, dgt::AbstractVector) = index(b, dgt)

_projection_workspace(::AbstractBasis) = nothing
_projection_workspace(b::AbelianBasis) = _abelian_index_workspace(b)

@inline _projected_amplitude(b::AbstractOnsiteBasis, dgt, ::Nothing) =
    index_nocheck(b, dgt)

@inline function _projected_amplitude(b::AbstractBasis, dgt, ::Nothing)
    coeff, pos = index_nocheck(b, dgt)
    coeff / order(b), pos
end

@inline function _projected_amplitude(b::AbelianBasis, dgt, workspace::Tuple)
    coeff, pos = index(b, dgt, workspace)
    coeff / order(b), pos
end

_projected_amplitude(b::AbstractBasis, dgt) =
    _projected_amplitude(b, dgt, _projection_workspace(b))

const PureTranslationOrbitBasis = Union{TranslationalBasis,TranslationalFermionBasis}
const CombinedTranslationOrbitBasis = Union{TranslationParityBasis,TranslationFlipBasis}
const TranslationOrbitBasis = Union{PureTranslationOrbitBasis,CombinedTranslationOrbitBasis}
const DiscreteOrbitBasis = Union{ParityBasis,FlipBasis,ParityFlipBasis}

# Each caller owns its buffers. The callback reads one distinct configuration
# and its ket amplitude at a time. The representative starts with amplitude
# R/|G| = 1/√(orbit size), and every group action supplies a phase.
_orbit_workspace(b::Union{AbstractOnsiteBasis,PureTranslationOrbitBasis}) = (similar(b.dgt), nothing)
_orbit_workspace(b::Union{CombinedTranslationOrbitBasis,DiscreteOrbitBasis}) =
    (similar(b.dgt), Set{int_type(b)}())
_orbit_workspace(b::AbelianBasis) =
    (similar(b.dgt), (Set{int_type(b)}(), _shallow_workspace(b.G), similar(b.dgt)))

# Preserve support for custom basis types that implement index and order but
# do not provide an orbit iterator. Built-in state bases avoid this scan.
_orbit_workspace(b::AbstractBasis) = (similar(b.dgt), similar(b.dgt))

function _foreach_orbit(f, b::AbstractBasis, i, dgt, lookup_dgt)
    workspace = _projection_workspace(b)
    for j in 1:_full_dimension(b.B, length(b))
        change!(dgt, j; base=b.B)
        copyto!(lookup_dgt, dgt)
        coeff, col = _projected_amplitude(b, lookup_dgt, workspace)
        col == i && !iszero(coeff) && f(dgt, conj(coeff))
    end
    nothing
end

@inline function _foreach_orbit(f, b::AbstractOnsiteBasis, i, dgt, ::Nothing)
    change!(b, i, dgt)
    f(dgt, 1)
    nothing
end

@inline function _orbit_member(f, dgt, seen, state, base, amplitude)
    state in seen && return nothing
    push!(seen, state)
    _orbit_member(f, dgt, nothing, state, base, amplitude)
end

@inline function _orbit_member(f, dgt, ::Nothing, state, base, amplitude)
    change!(dgt, state + one(state); base)
    f(dgt, amplitude)
    nothing
end

_advance_orbit_translation(state, step, complement, mask, ::Val{true}) =
    ((state >> step) | (state << complement)) & mask

_advance_orbit_translation(state, pow_shift, base_shift, mask, ::Val{false}) =
    _int_translate(state, pow_shift, base_shift)

_translation_wrap_sign(::TranslationOrbitBasis, state) = 1
_translation_wrap_sign(b::TranslationalFermionBasis, state) =
    b.evenN && isodd(state) ? -1 : 1

function _translation_orbit(f, b::TranslationOrbitBasis, initial, dgt, seen, amplitude)
    state = initial
    base = b.B
    step = b.A
    complement = length(b) - step
    if base == 2
        advance = (step, complement, (one(base) << length(b)) - one(base), Val(true))
    else
        advance = (base^complement, base^step, zero(base), Val(false))
    end
    for j in 1:ncycle(b)
        _orbit_member(f, dgt, seen, state, base, amplitude * b.C[j])
        amplitude *= _translation_wrap_sign(b, state)
        state = _advance_orbit_translation(state, advance...)
        state == initial && break
    end
    nothing
end

function _foreach_orbit(f, b::PureTranslationOrbitBasis, i, dgt, ::Nothing)
    state = content(b, i) - one(b.B)
    amplitude = norm(b, i) / order(b)
    _translation_orbit(f, b, state, dgt, nothing, amplitude)
end

function _foreach_orbit(f, b::CombinedTranslationOrbitBasis, i, dgt, seen)
    empty!(seen)
    state = content(b, i) - one(b.B)
    amplitude = norm(b, i) / order(b)
    _translation_orbit(f, b, state, dgt, seen, amplitude)
    _translation_orbit(f, b, _secondary_orbit_state(b, state), dgt, seen, b.P * amplitude)
end

_secondary_orbit_state(b::TranslationParityBasis, state) = _int_reverse(state, length(b), b.B)
_secondary_orbit_state(b::TranslationFlipBasis, state) = _int_spinflip(state, b.B^length(b) - one(b.B))

function _foreach_orbit(f, b::DiscreteOrbitBasis, i, dgt, seen)
    empty!(seen)
    state = content(b, i) - one(b.B)
    amplitude = norm(b, i) / order(b)
    _orbit_member(f, dgt, seen, state, b.B, amplitude)
    _discrete_orbit(f, b, state, dgt, seen, amplitude)
end

function _discrete_orbit(f, b::ParityBasis, state, dgt, seen, amplitude)
    reflected = _int_reverse(state, length(b), b.B)
    _orbit_member(f, dgt, seen, reflected, b.B, b.P * amplitude)
end

function _discrete_orbit(f, b::FlipBasis, state, dgt, seen, amplitude)
    inverted = _int_spinflip(state, b.B^length(b) - one(b.B))
    _orbit_member(f, dgt, seen, inverted, b.B, b.P * amplitude)
end

function _discrete_orbit(f, b::ParityFlipBasis, state, dgt, seen, amplitude)
    maxstate = b.B^length(b) - one(b.B)
    reflected = _int_reverse(state, length(b), b.B)
    _orbit_member(f, dgt, seen, reflected, b.B, b.P * amplitude)
    _orbit_member(f, dgt, seen, _int_spinflip(state, maxstate), b.B, b.Z * amplitude)
    _orbit_member(f, dgt, seen, _int_spinflip(reflected, maxstate), b.B, b.P * b.Z * amplitude)
end

function _foreach_orbit(f, b::AbelianBasis, i, dgt, workspace)
    seen, g, tmp = workspace
    empty!(seen)
    init!(g)
    amplitude = norm(b, i) / order(b)
    L = length(b)
    if b.B == 2 && L <= 62 && _has_all_benes(g)
        state = UInt64(content(b, i) - 1)
        _orbit_member(f, dgt, seen, state, b.B, amplitude)
        for _ in 2:order(g)
            for j in eachindex(g.s)
                state = _apply_generator_int(state, g, j, L)
                (g.s[j] = g.s[j] + 1) > g.g[j] ? (g.s[j] = 1) : break
            end
            _orbit_member(f, dgt, seen, state, b.B, amplitude * phase(g))
        end
    else
        change!(b, i, dgt)
        push!(seen, content(b, i))
        f(dgt, amplitude)
        for _ in 2:order(g)
            _apply_group_action!(dgt, g, b.B, tmp)
            state = index(dgt; base=b.B)
            state in seen && continue
            push!(seen, state)
            f(dgt, amplitude * phase(g))
        end
    end
    nothing
end

"""
    check_doublebasis_compatible(B1, B2)

Validate that two bases have the same length and local dimensions.
Throw an `ArgumentError` if they describe different product spaces.
"""
function check_doublebasis_compatible(B1::AbstractBasis, B2::AbstractBasis)
    length(B1) == length(B2) || throw(ArgumentError("DoubleBasis requires bases with the same length."))
    _same_local_dims(B1.B, B2.B) || throw(ArgumentError("DoubleBasis requires bases with the same local dimensions."))
    nothing
end

_same_local_dims(b1, b2) = b1 == b2
_same_local_dims(b1::Integer, b2::AbstractVector) = all(==(b1), b2)
_same_local_dims(b1::AbstractVector, b2::Integer) = _same_local_dims(b2, b1)

function _full_dimension(base::Integer, L)
    _check_index_capacity(Int, base, L)
    Int(base)^L
end
_full_dimension(base::AbstractVector, L) = prod(base)

"""
    basis_embedding(B::AbstractBasis)

Construct the sparse isometric embedding from coordinates in `B` to the full
tensor-product basis. The columns contain normalized physical amplitudes.
"""
function basis_embedding(B::AbstractBasis)
    full_dim = _full_dimension(B.B, length(B))
    rows = Int[]
    cols = Int[]
    vals = float(eltype(B))[]
    dgt, workspace = _orbit_workspace(B)
    for col in 1:size(B, 1)
        _foreach_orbit(B, col, dgt, workspace) do q, amplitude
            push!(rows, index(q; base=B.B))
            push!(cols, col)
            push!(vals, amplitude)
        end
    end
    sparse(rows, cols, vals, full_dim, size(B, 1))
end

#-----------------------------------------------------------------------------------------------------
# DoubleBasis
#-----------------------------------------------------------------------------------------------------
export DoubleBasis
"""
    DoubleBasis(B1, B2)

Describe a map from the source basis `B2` to the target basis `B1`. Both bases
must describe the same physical sites and local dimensions.

For basis embeddings `E1` and `E2`, [`symmetrizer`](@ref) returns the overlap
`E1' * E2`. [`operator`](@ref) and [`trans_inv_operator`](@ref) use the descriptor
to construct the physical operator block `E1' * H * E2`. The block can be
rectangular and the local terms may connect different symmetry sectors.
"""
struct DoubleBasis{Tb1<:AbstractBasis,Tb2<:AbstractBasis,Td<:AbstractVector,T} <: AbstractBasis
    dgt::Td
    B1::Tb1
    B2::Tb2
    B::T
end

function DoubleBasis(B1::AbstractBasis, B2::AbstractBasis)
    check_doublebasis_compatible(B1, B2)
    DoubleBasis(B1.dgt, B1, B2, B2.B)
end
eltype(b::DoubleBasis) = promote_type(eltype(b.B1), eltype(b.B2))
function change!(b::DoubleBasis, i::Integer)
    N = change!(b.B2, i)
    b.dgt .= b.B2.dgt
    N
end
change!(b::DoubleBasis, i::Integer, dgt::AbstractVector) = change!(b.B2, i, dgt)
index(b::DoubleBasis; check::Bool=false) = check ? index(b.B1) : index_nocheck(b.B1)
index(b::DoubleBasis, dgt::AbstractVector) = index(b.B1, dgt)
size(b::DoubleBasis) = size(b.B1, 1), size(b.B2, 2)
size(b::DoubleBasis, i::Integer) = isone(i) ? size(b.B1, 1) : isequal(i, 2) ? size(b.B2, 2) : 1
copy(b::DoubleBasis) = DoubleBasis(deepcopy(b.B1), deepcopy(b.B2))

_overlap_workspace(B::DoubleBasis) =
    (_orbit_workspace(B.B2), similar(B.B1.dgt), _projection_workspace(B.B1))

function _foreach_overlap_column(f, B::DoubleBasis, col, workspace)
    (dgt, orbit_workspace), target_dgt, project_workspace = workspace
    _foreach_orbit(B.B2, col, dgt, orbit_workspace) do q, amplitude
        copyto!(target_dgt, q)
        coeff, row = _projected_amplitude(B.B1, target_dgt, project_workspace)
        iszero(coeff) || f(row, coeff * amplitude)
    end
    nothing
end

"""
    (B::DoubleBasis)(v)

Apply the basis-overlap map from `B.B2` to `B.B1` by visiting the source
orbits. The result agrees with `symmetrizer(B) * v`.
"""
function (B::DoubleBasis)(v::AbstractVector)
    length(v) == size(B, 2) || throw(DimensionMismatch("Expected a vector of length $(size(B, 2)); got $(length(v))."))
    Base.require_one_based_indexing(v)
    T = promote_type(ComplexF64, eltype(v), eltype(B))
    out = zeros(T, size(B, 1))
    workspace = _overlap_workspace(B)
    for col in 1:size(B, 2)
        iszero(v[col]) && continue
        _foreach_overlap_column(B, col, workspace) do row, coeff
            out[row] += coeff * v[col]
        end
    end
    out
end

export symmetrizer
"""
    symmetrizer(B::DoubleBasis)

Return the sparse overlap map between the source and target bases. Its size is
`(size(B.B1, 1), size(B.B2, 1))`.
"""
function symmetrizer(B::DoubleBasis)
    m, n = size(B)
    T = float(eltype(B))
    colptr = Vector{Int}(undef, n + 1)
    rowval = Int[]
    nzval = T[]
    workspace = _overlap_workspace(B)
    # Several configurations in one source orbit can map to the same target row.
    # Accumulate them in a reusable workspace before writing each CSC column.
    accum = Dict{Int,T}()
    for col in 1:n
        first_row = length(rowval) + 1
        colptr[col] = first_row
        empty!(accum)
        _foreach_overlap_column(B, col, workspace) do row, coeff
            value = convert(T, coeff)
            old = get(accum, row, nothing)
            accum[row] = old === nothing ? value : old + value
        end
        append!(rowval, keys(accum))
        rows = view(rowval, first_row:length(rowval))
        sort!(rows)
        for row in rows
            push!(nzval, accum[row])
        end
    end
    colptr[end] = length(rowval) + 1
    sizehint!(rowval, length(rowval))
    sizehint!(nzval, length(nzval))
    SparseMatrixCSC(m, n, colptr, rowval, nzval)
end
