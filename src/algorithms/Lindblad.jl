#---------------------------------------------------------------------------------------------------
# Many-body Lindblad Form
#---------------------------------------------------------------------------------------------------
export lindblad, densitymatrix, expectation
"""
Lindblad Equation:
    ∂ₜρ = -i[H, ρ] + ∑ᵢ LᵢρLᵢ⁺ - 1/2 ∑ᵢ {Lᵢ⁺Lᵢ, ρ} 
The object `Lindblad` stores the data needed to apply the corresponding
many-body superoperator directly to a density matrix.
"""
struct Lindblad{T1, T2}
    H::Matrix{T1}
    L::Vector{Matrix{T2}}
end

"""
    lindblad(H, L)

Construct a [`Lindblad`](@ref) object from a Hamiltonian `H` and a collection of
jump operators `L`.

All inputs are materialized as dense matrices.
"""
function lindblad(H, L)
    Hmat = Array(H)
    jumps = [Array(l) for l in L]
    if isempty(jumps) && !isconcretetype(eltype(jumps))
        jumps = Matrix{eltype(Hmat)}[]
    end
    Lindblad(Hmat, jumps)
end
eltype(::Lindblad{T1, T2}) where {T1, T2} = promote_type(T1, T2)

#---------------------------------------------------------------------------------------------------
# Density Matrix
#---------------------------------------------------------------------------------------------------
"""
    DensityMatrix

Wrapper for a many-body density matrix used by the explicit Lindblad workflow.
"""
struct DensityMatrix{T}
    ρ::Matrix{T}
end
#---------------------------------------------------------------------------------------------------
"""
    densitymatrix(ρ)
    densitymatrix(ψ)
    densitymatrix(i, L; base=2)

Construct a [`DensityMatrix`](@ref) from an explicit matrix, a pure-state
vector, or a basis-state index.
"""
densitymatrix(ρ::AbstractArray) = DensityMatrix(ρ)
densitymatrix(ψ::AbstractVector) = DensityMatrix(ψ * ψ')
function densitymatrix(i::Integer, L::Integer; base::Integer=2)
    N = base ^ L
    ρ = zeros(N, N)
    ρ[i, i] = 1
    DensityMatrix(ρ)
end
#---------------------------------------------------------------------------------------------------
"""
    Array(dm::DensityMatrix)

Return the Hermitian matrix view of the wrapped density matrix.
"""
Array(dm::DensityMatrix) = Hermitian(dm.ρ)
"""
Normalize the density operator so that tr[ρ]=1.
"""
function LinearAlgebra.normalize!(dm::DensityMatrix)
    dm.ρ ./= tr(dm.ρ)
end
#---------------------------------------------------------------------------------------------------
"""
    expectation(O, dm::DensityMatrix)

Return the expectation value of observable `O` in the density matrix `dm`.
"""
expectation(O::AbstractMatrix, dm::DensityMatrix) = dot(adjoint(O), dm.ρ)
expectation(O::Hermitian, dm::DensityMatrix) = real(dot(adjoint(O), dm.ρ))
#---------------------------------------------------------------------------------------------------
"""
    entropy(dm::DensityMatrix; α=1, cutoff=1e-20)

Compute the entropy of a density matrix from its eigenvalues.
"""
function entropy(dm::DensityMatrix; α::Real=1, cutoff::Real=1e-20)
    λ = eigvals(Hermitian(dm.ρ))
    entropy(λ, α=α, cutoff=cutoff)
end

#---------------------------------------------------------------------------------------------------
# Lindblad Evolution
#---------------------------------------------------------------------------------------------------
# Keep a scalar real diagonal shift out of the matrix products. For a
# nonuniform diagonal, applying the differences directly also protects close
# levels within a Hamiltonian whose overall energy span is large.
struct _SplitHamiltonian{TH, TE}
    remainder::TH
    energies::Vector{TE}
end

const _WritableHamiltonian = Union{Matrix, SparseMatrixCSC,
    Diagonal{<:Any, <:Vector}, Bidiagonal{<:Any, <:Vector},
    Tridiagonal{<:Any, <:Vector}, SymTridiagonal{<:Any, <:Vector}}
const _HamiltonianWrapper = Union{Hermitian, Symmetric, UpperTriangular, LowerTriangular}

_writable_hamiltonian(H) = false
_writable_hamiltonian(H::_WritableHamiltonian) = true
_writable_hamiltonian(H::_HamiltonianWrapper) = _writable_hamiltonian(parent(H))

function _prepare_hamiltonian(H::AbstractMatrix)
    T = eltype(H)
    (_writable_hamiltonian(H) && isconcretetype(T) && T <: Union{Real, Complex}) || return H
    R = real(T)
    (isconcretetype(R) && R <: Union{Float16, Float32, Float64, Integer}) || return H
    n = size(H, 1)
    n == size(H, 2) && n > 0 || return H
    offset = real(H[1, 1])
    uniform = true
    for i in 1:n
        e = real(H[i, i])
        isfinite(e) || return H
        uniform &= e == offset
    end
    uniform && iszero(offset) && return H

    # Subtracting equal finite diagonal values is exact. For a general
    # diagonal, retain the original values for the pairwise differences.
    F = copy(H)
    for i in 1:n
        e = real(H[i, i])
        iszero(e) || (F[i, i] -= e)
    end
    _drop_hamiltonian_zeros!(F)
    return uniform ? F : _SplitHamiltonian(F, R[real(H[i, i]) for i in 1:n])
end

_drop_hamiltonian_zeros!(H) = nothing
_drop_hamiltonian_zeros!(H::SparseMatrixCSC) = dropzeros!(H)
_drop_hamiltonian_zeros!(H::_HamiltonianWrapper) =
    _drop_hamiltonian_zeros!(parent(H))

@inline function _diagonal_real_type(::Type{T}, a, x) where {T}
    if isconcretetype(T)
        R = real(T)
        isconcretetype(R) && return R
    end
    return float(promote_type(typeof(a), typeof(real(x))))
end

@inline function _diagonal_product(::Type{T}, a::AbstractFloat, b::AbstractFloat, x) where {T}
    R = _diagonal_real_type(T, a, x)
    ea, eb = R(a), R(b)
    gap = ea - eb
    isfinite(gap) && return gap * x
    # The gap may overflow even when its product with x fits. Halve the
    # opposite-sign energies first and restore the scale after multiplying.
    return ((ea / 2 - eb / 2) * x) * 2
end

@inline function _diagonal_product(::Type{T}, a::Integer, b::Integer, x) where {T}
    R = _diagonal_real_type(T, a, x)
    return R(widen(a) - widen(b)) * x
end
@inline function _diagonal_product(::Type{T}, a::Unsigned, b::Unsigned, x) where {T}
    R = _diagonal_real_type(T, a, x)
    return (a >= b ? R(a - b) : -R(b - a)) * x
end

function _coherent_apply!(out, H, ρ)
    mul!(out, H, ρ, -1im, false)
    mul!(out, ρ, H, 1im, true)
    return out
end

function _coherent_apply!(out, H::_SplitHamiltonian, ρ)
    _coherent_apply!(out, H.remainder, ρ)
    energies = H.energies
    T = eltype(out)
    @inbounds for j in axes(out, 2), i in axes(out, 1)
        out[i, j] -= 1im * _diagonal_product(T, energies[i], energies[j], ρ[i, j])
    end
    return out
end

"""
    *(lb::Lindblad, ρ::Matrix)

Apply the Lindblad generator to density matrix `ρ`.

Returns:
- The derivative-like matrix implied by the Lindblad equation, i.e. the right
  hand side of `dρ/dt = 𝓛(ρ)`.
"""
*(lb::Lindblad, ρ::Matrix) = _lindblad_apply(lb, ρ, _prepare_hamiltonian(lb.H))

function _lindblad_apply(lb::Lindblad, ρ::Matrix, H)
    L = lb.L
    T = complex(float(promote_type(eltype(lb), eltype(ρ))))
    out = Matrix{T}(undef, size(ρ))
    _coherent_apply!(out, H, ρ)
    isempty(L) && return out

    LdL = zeros(T, size(L[1]))
    tmp = Matrix{T}(undef, size(ρ))
    for l in L
        ld = l'
        mul!(tmp, l, ρ)
        mul!(out, tmp, ld, true, true)
        mul!(LdL, ld, l, true, true)
    end
    LdL ./= -2
    mul!(out, LdL, ρ, true, true)
    mul!(out, ρ, LdL, true, true)
    out
end
#---------------------------------------------------------------------------------------------------
"""
    (lb::Lindblad)(dm::DensityMatrix, dt=0.05; order=5)

Advance density matrix `dm` by one truncated-Taylor time step of size `dt`.

Returns:
- A new [`DensityMatrix`](@ref).
"""
function (lb::Lindblad)(dm::DensityMatrix, dt::Real=0.05; order::Integer=5)
    ρ = dm.ρ
    mat = Array(ρ)
    H = _prepare_hamiltonian(lb.H)
    dρ = dt * _lindblad_apply(lb, ρ, H)
    mat += dρ
    for i = 2:order
        dρ = (dt/i) * _lindblad_apply(lb, dρ, H)
        mat += dρ
    end
    DensityMatrix(mat)
end


#---------------------------------------------------------------------------------------------------
# Single-body Lindblad Form
#---------------------------------------------------------------------------------------------------
export quadraticlindblad, covariancematrix,majoranaform, fermioncorrelation
"""
    QuardraticLindblad

Internal container for the affine covariance-matrix evolution law used by the
quadratic Lindblad workflow.
"""
struct QuardraticLindblad{T1 <: Real, T2 <: Real, T3 <: Real} 
    X::Matrix{T1}
    Y::Matrix{T2}
    Z::Vector{Matrix{T3}}
end
#---------------------------------------------------------------------------------------------------
const _IntegerJump = Union{Integer,Complex{<:Integer}}

_jump_entry_type(x) = typeof(x)
function _jump_entry_type(x::Complex{T}) where {T <: Integer}
    isconcretetype(T) && return typeof(x)
    Complex{promote_type(typeof(real(x)), typeof(imag(x)))}
end

_jump_storage_type(A) = isempty(A) ? Float64 : mapreduce(_jump_entry_type, promote_type, A)
_jump_storage_type(A::SparseMatrixCSC) = _jump_storage_type(nonzeros(A))

function _quadratic_product_input(A::AbstractMatrix{T}) where {T}
    # Complex{Integer} is concrete but its fields still have abstract types.
    type_erased = isconcretetype(T) ? T <: Complex{<:Integer} && !isconcretetype(real(T)) :
        typeintersect(T, _IntegerJump) !== Union{}
    if type_erased
        S = _jump_storage_type(A)
        work_type = S <: _IntegerJump && isbitstype(S) ? float(S) : S
        return convert(AbstractMatrix{work_type}, A)
    end
    T <: _IntegerJump && isbitstype(T) ? float.(A) : A
end

"""
    quadraticlindblad(H, L, M=Matrix[])

Construct the quadratic Lindblad generator acting on Majorana covariance
matrices from Hamiltonian matrix `H`, linear jump matrix `L`, and optional
quadratic dissipative terms `M`.

Fixed-width integer jump coefficients are converted to floating point before
forming the jump products. Use `BigInt` coefficients for exact integer products.
"""
function quadraticlindblad(
    H::AbstractMatrix,
    L::AbstractMatrix,
    M::AbstractVector{<:AbstractMatrix}=Matrix[]
)
    Lwork = _quadratic_product_input(L)
    B = Lwork * Lwork'
    X = H - 2 * real(B)
    Y = 4 * imag(B)
    if isempty(M)
        Z = Matrix{eltype(X)}[]
    else
        Mwork = map(_quadratic_product_input, M)
        X += 8 * sum(Ms^2 for Ms in Mwork)
        Z = [convert(Matrix, 4 * Ms) for Ms in Mwork]
    end
    QuardraticLindblad(convert(Matrix, X), convert(Matrix, Y), Z)
end

#---------------------------------------------------------------------------------------------------
# Majorana Covariant Matrix
#---------------------------------------------------------------------------------------------------
"""
    CovarianceMatrix

Container for a Majorana covariance matrix together with the corresponding
number of fermionic modes.
"""
struct CovarianceMatrix{T <: Real}
    Γ::Matrix{T}
    N::Integer
end
#---------------------------------------------------------------------------------------------------
"""
    covariancematrix(Γ)
    covariancematrix(n)

Construct a [`CovarianceMatrix`](@ref) either from an explicit covariance
matrix `Γ` or from a vector of mode occupations `n`.
For an integer occupation vector of length `N`, the upper-right block is
diagonal with entries `1 - 2n[i]`, evaluated in the promoted floating-point type.
"""
function covariancematrix(Γ::AbstractMatrix{<:Real})
    N = size(Γ, 1) ÷ 2 
    CovarianceMatrix(Γ, N)
end

function covariancematrix(n::AbstractVector{<:Integer})
    N = length(n)
    T = promote_type(Float64, eltype(n))
    if !isconcretetype(T)
        T = mapreduce(x -> promote_type(Float64, typeof(x)), promote_type, n; init=Float64)
    end
    Γ = zeros(T, 2N, 2N)
    for (i, occupation) in enumerate(n)
        value = one(T) - 2 * T(occupation)
        Γ[i, N + i] = value
        Γ[N + i, i] = -value
    end
    CovarianceMatrix(Γ, N)
end
#---------------------------------------------------------------------------------------------------
"""
    fermioncorrelation(cm::CovarianceMatrix)
    fermioncorrelation(cm::CovarianceMatrix, i)

Recover fermionic correlation blocks from a Majorana covariance matrix.

Returns:
- For the one-argument form, a pair `(A, B)` of correlation blocks.
- For the two-argument form, one selected correlation block.
"""
function fermioncorrelation(cm::CovarianceMatrix)
    Γ, n = cm.Γ, cm.N
    Γ11, Γ12, Γ21, Γ22 = Γ[1:n,1:n], Γ[1:n,n+1:2n], Γ[n+1:2n,1:n], Γ[n+1:2n,n+1:2n]
    A = (Γ21 - Γ12 + 1im * Γ11 + 1im * Γ22) / 4 + I / 2
    B = (Γ21 + Γ12 + 1im * Γ11 - 1im * Γ22) / 4
    A, B
end

function fermioncorrelation(cm::CovarianceMatrix, i::Integer)
    Γ, n = cm.Γ, cm.N
    Γ11, Γ12, Γ21, Γ22 = Γ[1:n,1:n], Γ[1:n,n+1:2n], Γ[n+1:2n,1:n], Γ[n+1:2n,n+1:2n]
    if i == 1
        (Γ21 - Γ12 + 1im * Γ11 + 1im * Γ22) / 4 + I / 2
    elseif i == 2
        (Γ21 + Γ12 + 1im * Γ11 - 1im * Γ22) / 4
    elseif i == 3
        (-Γ21 - Γ12 + 1im * Γ11 - 1im * Γ22) / 4
    else
        error("i should equals to 1, 2, or 3.")
    end
end


#---------------------------------------------------------------------------------------------------
# Evolution of Covariance Matrix
#---------------------------------------------------------------------------------------------------
"""
    *(ql::QuardraticLindblad, Γ)

Apply the homogeneous part of the quadratic Lindblad evolution equation to a
covariance matrix `Γ`.
"""
function *(ql::QuardraticLindblad, Γ::AbstractMatrix{<:Real})
    T = promote_type(eltype(ql.X), eltype(Γ))
    out = Matrix{T}(undef, size(Γ))
    mul!(out, transpose(ql.X), Γ, true, false)
    mul!(out, Γ, ql.X, true, true)
    if !isempty(ql.Z)
        tmp = Matrix{T}(undef, size(Γ))
        for Zs in ql.Z
            mul!(tmp, transpose(Zs), Γ)
            mul!(out, tmp, Zs, true, true)
        end
    end
    out
end
#---------------------------------------------------------------------------------------------------
"""
    (ql::QuardraticLindblad)(cm::CovarianceMatrix, dt=0.05; order=5)

Advance covariance matrix `cm` by one truncated-Taylor time step.
"""
function (ql::QuardraticLindblad)(cm::CovarianceMatrix, dt::Real=0.05; order::Integer=5)
    Γ = cm.Γ
    mat = Array(Γ)
    dΓ = dt * (ql * Γ + ql.Y)
    mat += dΓ
    for i=2:order 
        dΓ = (dt/i) * (ql * dΓ)
        mat += dΓ
    end
    CovarianceMatrix(mat, cm.N)
end

#---------------------------------------------------------------------------------------------------
"""
    majoranaform(A::AbstractMatrix, B::AbstractMatrix)

Return the Majorana quadratic form
    Ĥ = -i/4 ∑ Hᵢⱼ ωᵢωⱼ 
from the fermion quadratic form
    Ĥ = 1/2 ∑(Aᵢⱼ cᵢ⁺cⱼ + Bᵢⱼcᵢ⁺cⱼ⁺ + h.c.).

The Hermitian conjugate and fermion anticommutation reduce the inputs to
`(A + A') / 2` and `(B - transpose(B)) / 2`, respectively.
"""
function majoranaform(A::AbstractMatrix, B::AbstractMatrix)
    Ah = (A + A') / 2
    Ba = (B - transpose(B)) / 2
    AR, AI, BR, BI = real(Ah), imag(Ah), real(Ba), imag(Ba)
    [-AI-BI AR-BR; -AR-BR -AI+BI]
end
