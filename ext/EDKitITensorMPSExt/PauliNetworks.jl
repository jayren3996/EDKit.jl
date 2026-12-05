#---------------------------------------------------------------------------------------------------
"""
Convert doubled local Hilbert space coordinates to Pauli-basis coordinates:
    T[i,:,:] = σⁱ/2
The orthogonality is from Tr[σⁱσʲ] = 2δⁱʲ.
The expectation ⟨ψ|σᵅ|ψ⟩ in the tranfermatrix is
    Bᵅ = Ā⋅σᵅ⋅A / 2

This tensor is used by the Pauli-MPS/MPO conversion routines.
"""
const PAULI_CONVERSION = let T = zeros(ComplexF64, 4, 2, 2)
    for i in 1:4
        T[i, :, :] += conj.(PAULI[i]) / 2
    end
    T
end
#---------------------------------------------------------------------------------------------------
"""
Reverse Pauli conversion:
    ∑ᵢ T⁻¹[:,:,i]⊗T[i,:,:] = δ[2×2,2×2]

This tensor maps Pauli-basis coordinates back to operator-space coordinates.
"""
const PAULI_INV_CONV = let T = zeros(ComplexF64, 2, 2, 4)
    for i in 1:4
        T[:, :, i] += PAULI[i]
    end
    T
end
#---------------------------------------------------------------------------------------------------
#---------------------------------------------------------------------------------------------------
# MPS/MPO
#---------------------------------------------------------------------------------------------------
"""
Construct the auxiliary-space symmetrizer used when converting doubled tensor
networks into Pauli-space tensor networks.
"""
function _umat(n::Int64)
    B1 = ParityBasis(L=2, p=1, base=n)      # symmetric basis
    B2 = ParityBasis(L=2, p=-1, base=n)     # anti-symmetrix basis
    n1, n2 = size(B1, 1), size(B2, 1)
    out = zeros(ComplexF64, n^2, n^2)       # whole space
    for i in 1:n1                           # fill in the element in symmetric space
        a = 1 / change!(B1, i)              # normalization
        out[index(B1.dgt; base=n), i] += a
        reverse!(B1.dgt)                    # symmetrization
        out[index(B1.dgt; base=n), i] += a
    end
    for i in 1:n2                           # fill in the element in the anti-symmetric space
        j = n1 + i
        b = 1im / change!(B2, i)
        out[index(B2.dgt; base=n), j] += b
        reverse!(B2.dgt)
        out[index(B2.dgt; base=n), j] -= b
    end
    out
end
const lru_umat = LRU{Int64, Matrix{ComplexF64}}(maxsize=30)
"""
Memoized wrapper around [`_umat`](@ref).
"""
function cached_umat(n::Int64)
    get!(lru_umat, n) do
        _umat(n)
    end
end

function real_pauli_network!(P, links)
    # In this bond basis, exchanging the two layers acts as complex conjugation.
    for (i, link) in enumerate(links)
        if !isnothing(link)
            n = dim(link)
            u = cached_umat(n)
            l0 = commonind(P[i], P[i+1])
            l = Index(n^2, tags="Link,l=$i")
            P[i] *= ITensor(u, l0, l)
            P[i+1] = ITensor(u', l, l0) * P[i+1]
        end
        P[i] = real(P[i])
    end
    P[end] = real(P[end])
    return P
end
#---------------------------------------------------------------------------------------------------
"""
Convert a pure-state MPS to a Pauli-basis MPS representation of the
corresponding operator-space object.

Arguments:
- `ψ`: input MPS.
- `S`: Pauli site indices.

Returns:
- A Pauli-space `MPS`.
"""
function mps2pmps(ψ::MPS, S::AbstractVector)
    s = siteinds(ψ)
    L = length(s)
    if L == 1
        C = ITensor(PAULI_CONVERSION, S[1], s[1]', s[1])
        return MPS([real(ψ[1]' * conj(ψ[1]) * C)])
    end
    psi = MPS(L)

    # create doubled tensor
    psi[1] = begin
        l1 = linkind(ψ, 1)
        Cl = combiner(l1, l1')
        C = ITensor(PAULI_CONVERSION, S[1], s[1]', s[1])
        # Bᵅ = Ā⋅σᵅ⋅A / 2
        ψ[1]' * conj(ψ[1]) * C * Cl
    end

    for i in 2:L-1
        li = linkind(ψ, i)
        Cl2 = combiner(li, li')
        C = ITensor(PAULI_CONVERSION, S[i], s[i]', s[i])
        psi[i] = ψ[i]' * conj(ψ[i]) * C * Cl * Cl2
        Cl = Cl2
    end

    psi[L] = begin
        C = ITensor(PAULI_CONVERSION, S[L], s[L]', s[L])
        ψ[L]' * conj(ψ[L]) * C * Cl
    end

    real_pauli_network!(psi, linkinds(ψ))
end
#---------------------------------------------------------------------------------------------------
"""
    pmps2mpo(ψ, s)

Convert Pauli MPS to MPO.
"""
function pmps2mpo(ψ::MPS, s::AbstractVector)
    L = length(s)
    S = siteinds(ψ)
    @assert length(ψ) == L
    O = MPO(L)
    for i in eachindex(s)
        si = s[i]
        C = ITensor(PAULI_INV_CONV, si', si, S[i])
        O[i] = C * ψ[i]
    end
    O
end
#---------------------------------------------------------------------------------------------------

"""
    mpo2pmpo(H, S)

Represent the map `ρ ↦ H * ρ * H'` as an MPO on the Pauli site indices `S`.
The physical map is independent of the bond gauge chosen for `H`.
"""
function mpo2pmpo(H::MPO, S::AbstractVector)
    L = length(H)
    PH = MPO(L)
    links = linkinds(H)
    combiners = [isnothing(l) ? ITensor(1.0) : combiner(l, l'') for l in links]

    for i in 1:L
        s = siteind(H, i)
        # The conjugate layer supplies the right action of H†. Both row
        # indices belong to the output, and both column indices to the input.
        C = ITensor(PAULI_CONVERSION, S[i]', s', s''')
        C2 = ITensor(PAULI_INV_CONV, s, s'', S[i])
        T = H[i] * dag(H[i]'') * C * C2
        i > 1 && (T *= combiners[i-1])
        i < L && (T *= combiners[i])
        PH[i] = T
    end

    real_pauli_network!(PH, links)
end

#---------------------------------------------------------------------------------------------------
# Function on Pauli basis
#---------------------------------------------------------------------------------------------------
"""
    density_norm(ψ::MPS)

Return the magnitude of the all-identity Pauli coefficient. On `L` sites
this equals `abs(tr(ρ)) / 2^L` for the represented operator `ρ`.
"""
function density_norm(ψ::MPS)
    s = siteinds(ψ)
    V = ITensor(1.0)
    for j in eachindex(s)
        V *= ψ[j] * state(s[j], 1)
    end
    scalar(V) |> abs
end
#---------------------------------------------------------------------------------------------------
function pauli_identity_environments(ψ::MPS, s)
    L = Vector{ITensor}(undef, length(s))
    R = similar(L)
    L[1] = ITensor(1.0)
    R[end] = ITensor(1.0)
    for j in 2:length(s)
        L[j] = L[j-1] * (ψ[j-1] * state(s[j-1], 1))
    end
    for j in length(s)-1:-1:1
        R[j] = R[j+1] * (ψ[j+1] * state(s[j+1], 1))
    end
    return L, R
end

function normalize_density_expect!(out, ψ::MPS, s, R)
    identity_amplitude = real(scalar(ψ[1] * state(s[1], 1) * R[1]))
    out ./= identity_amplitude
end

"""
    density_expect(ψ::MPS, o::Integer; normalize=true)
    density_expect(ψ::MPS, h::AbstractMatrix; normalize=true)

Compute local expectation values from a Pauli-space MPS. Pass a Pauli label
`o` (1 through 4 for I, X, Y, Z) to evaluate it at every site, or pass a
Hermitian matrix `h` acting on `n` qubits to evaluate it on every contiguous
block of `n` sites.

By default, divide by the all-identity Pauli coefficient, so the identity
has expectation value one. Use `normalize=false` for the raw contractions.
"""
function density_expect(ψ::MPS, o::Integer; normalize::Bool=true)
    s = siteinds(ψ)
    L, R = pauli_identity_environments(ψ, s)
    out = Vector{Float64}(undef, length(s))
    for j in eachindex(s)
        V = ψ[j] * state(s[j], o)
        out[j] = L[j] * V * R[j] |> scalar |> real
    end
    normalize && normalize_density_expect!(out, ψ, s, R)
    out
end
#---------------------------------------------------------------------------------------------------
function density_expect(ψ::MPS, h::AbstractMatrix; normalize::Bool=true)
    n = round(Int, log(2, size(h, 1)))
    hl = pauli_list(h)
    s = siteinds(ψ)
    L, R = pauli_identity_environments(ψ, s)
    out = Vector{Float64}(undef, length(s)-n+1)
    for j in eachindex(out)
        V = L[j]
        for k in j:j+n-1
            V = V * ψ[k]
        end
        V = V * R[j+n-1]
        vec = Array(V, s[j+n-1:-1:j]...)
        list = reshape(vec, :)
        out[j] = dot(list, hl)
    end
    normalize && normalize_density_expect!(out, ψ, s, R)
    out
end
