"""
    mps2vec(psi::MPS)

Convert an MPS to a dense state vector.

Returns:
- A vector in EDKit's row-major site-order convention.
"""
function mps2vec(psi::MPS)
    v = ITensor(1.0)
    for t in psi
        v *= t
    end
    T = Array(v, reverse(siteinds(psi))...)
    reshape(T, :)
end
#----------------------------------------------------------------------------------------------------
"""
    mps2vec(psi::MPS, B)

Convert an MPS to coordinates in the symmetry-reduced basis `B`.

This routine is exact when `psi` already lies in the symmetry sector described
by `B`. In that case it reconstructs the sector amplitudes from the amplitude on
each representative product state together with the normalization/orbit data of
`B`.

It is not a generic orthogonal projector for arbitrary MPS outside the sector:
for a general state, use an explicit projection constructed from the basis if
you need the true projected coefficients.
"""
function mps2vec(psi::MPS, B::AbstractBasis)
    L = length(psi)
    s = siteinds(psi)
    local_states = [[psi[j] * state(s[j], n) for n in 1:B.B] for j in 1:L]
    T = mapreduce(eltype, promote_type, psi)
    v = Vector{T}(undef, size(B, 1))
    for i in eachindex(v)
        R = change!(B, i)
        val = ITensor(1.0)
        for j in 1:L
            val *= local_states[j][B.dgt[j]+1]
        end
        v[i] = scalar(val) * order(B) / R
    end
    v
end
#----------------------------------------------------------------------------------------------------
"""
    vec2mps(v::AbstractVector, s)

Convert a state vector `v` into an MPS on the ITensor site indices `s`.

The vector is interpreted in EDKit's row-major site ordering convention, then
reshaped into a tensor and wrapped as an `MPS`.
"""
function vec2mps(v::AbstractVector, s::AbstractVector{<:Index})
    T = vec2tensor(v; base=space(s[1]))
    MPS(T, s)
end
#----------------------------------------------------------------------------------------------------
#=---------------------------------------------------------------------------------------------------
MPS constructions
---------------------------------------------------------------------------------------------------=#
"""
    pbcmps(sites, tensors)

Construct an MPS from a list of tensor.

Arguments:
- `sites`: physical site indices.
- `tensors`: local array data for a periodic-boundary-style construction.

Returns:
- An MPS normalized after summing over the boundary-sector contributions.
"""
function pbcmps(
    sites::AbstractVector,
    tensors::AbstractVector{<:AbstractArray}
)
    L = length(sites)
    link = map(1:L-1) do i
        χ = size(tensors[i], 2)
        Index(χ, "Link,l=$i")
    end
    ltensor, rtensor = tensors[1], tensors[end]
    χ = size(ltensor, 1)

    ψ = MPS(L)
    for i in 2:L-1
        ψ[i] = ITensor(tensors[i], link[i-1], link[i], sites[i])
    end

    # Fix boundary |1⟩⟨1|
    ψ[1] = ITensor(ltensor[1, :, :], link[1], sites[1])
    ψ[L] = ITensor(rtensor[:, 1, :], link[L-1], sites[L])

    res = deepcopy(ψ)
    for n in 2:χ    # Fix boundary |n⟩⟨n|
        ψ[1] = ITensor(ltensor[n, :, :], link[1], sites[1])
        ψ[L] = ITensor(rtensor[:, n, :], link[L-1], sites[L])
        res += ψ
    end

    orthogonalize!(res, 1)
    normalize!(res)
end
#----------------------------------------------------------------------------------------------------
ITensors.SiteTypes.state(s::Index, v::AbstractVector) = ITensor(v, s)
"""
productstate(s, states)

Return a product MPS

Arguments:
- s     : Vector of indices
- states: Vector of vector representing local states

Returns:
- A product-state `MPS` with bond dimension `1`.
"""
function productstate(s::AbstractVector{<:Index}, states::AbstractVector{<:AbstractVector})
    L, d = length(s), length(states[1])
    L == 1 && return MPS([ITensor(states[1], s[1])])
    link = [Index(1, "Link,l=$i") for i in 1:L-1]
    ψ = MPS(L)
    ψ[1] = ITensor(reshape(states[1], d, 1), s[1], link[1])
    ψ[L] = ITensor(reshape(states[L], d, 1), s[L], link[L-1])
    for i in 2:L-1
        ψ[i] = ITensor(reshape(states[i], d, 1, 1), s[i], link[i-1], link[i])
    end
    ψ
end

#=---------------------------------------------------------------------------------------------------
MPS properties
---------------------------------------------------------------------------------------------------=#
"""
    ent_specs(ψ::MPS, b::Integer)

Return the squared Schmidt singular values across the bond between sites `b`
and `b+1`. For a normalized MPS these are the reduced density matrix
eigenvalues. The vector routine [`ent_spec`](@ref EDKit.ent_spec) returns the singular
values themselves.
"""
function ent_specs(ψ::MPS, b::Integer)
    ψ = orthogonalize(ψ, b)
    isone(b) && return svd(ψ[b], siteind(ψ, b)).spec.eigs
    svd(ψ[b], (linkind(ψ, b-1), siteind(ψ, b))).spec.eigs
end
#----------------------------------------------------------------------------------------------------
"""
    ent_specs!(ψ::MPS, b::Integer)

Return the squared Schmidt singular values, as in [`ent_specs`](@ref),
and move the orthogonality center of `ψ` to site `b`.
"""
function ent_specs!(ψ::MPS, b::Integer)
    orthogonalize!(ψ, b)
    isone(b) && return svd(ψ[b], siteind(ψ, b)).spec.eigs
    svd(ψ[b], (linkind(ψ, b-1), siteind(ψ, b))).spec.eigs
end
#----------------------------------------------------------------------------------------------------
"""
    ent_S(ψ::MPS, b::Integer)

Return entanglement entropy between site `b` and `b+1`.

Arguments:
- ψ: MPS
- b: Link index

Returns:
- The entropy associated with the cut at bond `b`.
"""
function ent_S(ψ::MPS, b::Integer)
    spec = ent_specs(ψ, b)
    entropy(spec)
end
#----------------------------------------------------------------------------------------------------
"""
    ent_S!(ψ::MPS, b::Integer)

In-place version of [`ent_S`](@ref) that may move the orthogonality
center of `ψ`.
"""
function ent_S!(ψ::MPS, b::Integer)
    spec = ent_specs!(ψ, b)
    entropy(spec)
end
#----------------------------------------------------------------------------------------------------
"""
    ent_S(ψ::MPS)

Return entanglement entropies along the full chain.

Arguments:
- ψ: MPS

Returns:
- S: Vector of entropy
"""
function ent_S(ψ::MPS)
    L = length(ψ)
    S = Vector{Float64}(undef, L)
    ψ = orthogonalize(ψ, 1)
    for i in 1:L
        S[i] = ent_S!(ψ, i)
    end
    S
end
