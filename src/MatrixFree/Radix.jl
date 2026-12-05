# Local transitions in mixed-radix product coordinates. Each term reads only
# the digits on its support; its transition offsets contain no many-body rows.
struct _RadixSite{T<:Integer}
    stride::T
    dimension::T
end

struct _RadixDigit{D}
    stride_divisor::D
    dimension_divisor::D
    dimension::Int
end

# Julia's precomputed divisors preserve exact quotient and remainder values.
# Keep ordinary division available for index types without this optimization.
_radix_divisor(n::Integer) = n
if isdefined(Base, :BitInteger) && isdefined(Base, :MultiplicativeInverses) &&
        isdefined(Base.MultiplicativeInverses, :multiplicativeinverse)
    _radix_divisor(n::Base.BitInteger) = Base.MultiplicativeInverses.multiplicativeinverse(n)
end

struct _RadixTerm{T<:Integer,V,D}
    sites::Vector{_RadixDigit{D}}
    starts::Vector{Int}
    fixed_offsets::Vector{T}
    transition_offsets::Vector{T}
    values::Vector{V}
end

struct _RadixProductPlan{T<:Integer,V,D,S,I}
    terms::Vector{_RadixTerm{T,V,D}}
    source_lookup::S
    target_indices::I
end

_radix_dimension(base::Integer, site) = base
_radix_dimension(base::AbstractVector, site) = base[site]

function _radix_sites(::Type{T}, basis) where {T<:Integer}
    sites = Vector{_RadixSite{T}}(undef, length(basis))
    stride = one(T)
    for i in reverse(eachindex(sites))
        dimension = T(_radix_dimension(basis.B, i))
        sites[i] = _RadixSite(stride, dimension)
        stride *= dimension
    end
    sites
end

function _radix_offsets(sites::Vector{_RadixSite{T}}, dimension) where {T}
    offsets = Vector{T}(undef, dimension)
    for code in eachindex(offsets)
        digits = T(code - 1)
        offset = zero(T)
        for site in Iterators.reverse(sites)
            digits, digit = divrem(digits, site.dimension)
            offset += digit * site.stride
        end
        offsets[code] = offset
    end
    offsets
end

function _radix_term(M::SparseMatrixCSC, support, sites_by_index, digits_by_index, transpose_terms)
    active = filter(i -> !isone(sites_by_index[i].dimension), support)
    sites = sites_by_index[active]
    offsets = _radix_offsets(sites, size(M, 1))
    # Gathering traverses rows and scattering traverses columns. The local
    # transpose changes traversal order while preserving coefficient values.
    transitions = transpose_terms ? copy(transpose(M)) : copy(M)
    _RadixTerm(digits_by_index[active], transitions.colptr, offsets,
        offsets[rowvals(transitions)], nonzeros(transitions))
end

function _compile_radix_terms(opt, basis, ::Type{T}; transpose_terms=false) where T
    _has_jw_parity(opt) && return nothing
    isbitstype(T) || return nothing
    sites = _radix_sites(T, basis)
    all(site -> site.stride > 0 && site.dimension > 0, sites) || return nothing
    D = typeof(_radix_divisor(one(T)))
    digits = _RadixDigit{D}[_RadixDigit(_radix_divisor(site.stride),
        _radix_divisor(site.dimension), Int(site.dimension)) for site in sites]
    terms = Vector{_RadixTerm{T,_term_eltype(opt),D}}(undef, length(opt))
    for k in eachindex(opt.M, opt.I)
        M, support = opt.M[k], opt.I[k]
        M isa SparseMatrixCSC || return nothing
        all(i -> 1 <= i <= length(sites), support) && allunique(support) || return nothing
        dimension = prod(i -> Int(sites[i].dimension), support; init=1)
        size(M) == (dimension, dimension) || return nothing
        terms[k] = _radix_term(M, support, sites, digits, transpose_terms)
    end
    terms
end

const _RadixProductBasis = Union{TensorBasis,MixedTensorBasis,ProjectedBasis}

_prepare_radix_product(opt, source, target) = nothing
function _prepare_radix_product(opt, source::_RadixProductBasis, target::_RadixProductBasis)
    length(source) == length(target) && _same_local_dims(source.B, target.B) || return nothing
    terms = _compile_radix_terms(opt, target, int_type(target); transpose_terms=true)
    terms === nothing && return nothing
    source_lookup = source isa ProjectedBasis ? _projected_product_lookup(source.I) : _FullProductLookup()
    target_indices = target isa ProjectedBasis ? target.I : nothing
    _RadixProductPlan(terms, source_lookup, target_indices)
end

@inline _radix_state(::Nothing, row, ::Type{T}) where {T} = T(row - 1)
@inline _radix_state(indices, row, ::Type{T}) where {T} = @inbounds indices[row] - one(T)

@inline function _foreach_radix_transition(f, terms::Vector{<:_RadixTerm}, state)
    @inbounds for term in terms
        code = 0
        for site in term.sites
            digit = rem(div(state, site.stride_divisor), site.dimension_divisor)
            code = code * site.dimension + Int(digit)
        end
        local_index = code + 1
        remaining = state - term.fixed_offsets[local_index]
        for p in term.starts[local_index]:(term.starts[local_index + 1] - 1)
            f(remaining + term.transition_offsets[p], term.values[p])
        end
    end
    nothing
end

_add_matrixfree!(target, plan::_RadixProductPlan, rhs, α) =
    _apply_radix_product!(target, plan, rhs, α)

function _apply_radix_product!(target::AbstractVector, plan::_RadixProductPlan{T}, rhs, α, range=axes(target, 1)) where T
    @inbounds for row in range
        state = _radix_state(plan.target_indices, row, T)
        _foreach_radix_transition(plan.terms, state) do source, value
            col = _product_index(plan.source_lookup, source)
            iszero(col) || (target[row] += value * (α * rhs[col]))
        end
    end
    target
end

# For a local matrix element the unaffected sites have identical labels in
# the bra and ket. Visit consecutive values of the least significant free
# sites together, updating contiguous slices of the two state vectors.
struct _TensorBlockTerm{T}
    width::Int
    groups::Vector{_RadixSite{Int}}
    blocks::Int
    rows::Vector{Int}
    cols::Vector{Int}
    values::Vector{T}
end

function _tensor_block_term(M, support, sites)
    allunique(support) || throw(ArgumentError("Local operator sites must be distinct."))
    selected = sites[support]
    dim = prod(site -> site.dimension, selected; init=1)
    size(M) == (dim, dim) || throw(DimensionMismatch("Local matrix size disagrees with site dimensions."))
    groups = _RadixSite{Int}[]
    for i in reverse(eachindex(sites))
        i in support && continue
        site = sites[i]
        if !isempty(groups) && last(groups).stride * last(groups).dimension == site.stride
            run = pop!(groups)
            push!(groups, _RadixSite(run.stride, run.dimension * site.dimension))
        else
            push!(groups, site)
        end
    end
    width = !isempty(groups) && first(groups).stride == 1 ? popfirst!(groups).dimension : 1
    blocks = prod(g -> g.dimension, groups; init=1)
    offsets = _radix_offsets(selected, size(M, 1))
    rows, cols, values = findnz(M)
    _TensorBlockTerm(width, groups, blocks, offsets[rows], offsets[cols], values)
end

function _prepare_full_tensor(H, source, target)
    source isa Union{TensorBasis,MixedTensorBasis} && target isa Union{TensorBasis,MixedTensorBasis} ||
        return nothing
    _has_jw_parity(H) && return nothing
    sites = _radix_sites(Int, source)
    [_tensor_block_term(m, ind, sites) for (m, ind) in zip(H.M, H.I)]
end

@inline function _tensor_block_offset(groups, j)
    isempty(groups) && return 0
    offset = 0
    @inbounds for i in 1:length(groups)-1
        group = groups[i]
        j, r = divrem(j, group.dimension)
        offset += r * group.stride
    end
    offset + j * last(groups).stride
end

function _add_tensor_term!(y, term, x, α)
    for j in 0:term.blocks-1
        base = _tensor_block_offset(term.groups, j)
        @inbounds for k in eachindex(term.values)
            a = base + term.rows[k]
            b = base + term.cols[k]
            value = term.values[k]
            @simd for p in 1:term.width
                y[a + p] += value * (α * x[b + p])
            end
        end
    end
    y
end

function _add_matrixfree!(y, terms::Vector{<:_TensorBlockTerm}, x, α)
    for term in terms
        _add_tensor_term!(y, term, x, α)
    end
    y
end

# A single ordinary multiplication can amortize setting up local strides if
# enough spectator configurations repeat each local matrix. Read the live
# terms here so edits are visible without preparing another plan.
function _add_action!(y::AbstractVector, H::Operator{T,B,M}, x::AbstractVector, α) where
        {T,B<:Union{TensorBasis,MixedTensorBasis},M<:SparseMatrixCSC}
    if length(x) >= 256 && all(m -> size(m, 1) <= length(x) ÷ 16 && nnz(m) <= 4096, H.M)
        sites = _radix_sites(Int, H.B)
        for (m, ind) in zip(H.M, H.I)
            _add_tensor_term!(y, _tensor_block_term(m, ind, sites), x, α)
        end
        return y
    end
    _apply_columns!(y, H, axes(x, 1), x, α)
end
