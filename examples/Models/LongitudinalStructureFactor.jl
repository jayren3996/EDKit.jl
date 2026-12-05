using EDKit, LinearAlgebra, Random
using KrylovKit: eigsolve

# Periodic antiferromagnetic spin-1/2 Heisenberg chain.
L, k0, q_index = 8, 0, 3
N = L ÷ 2
q = 2π * q_index / L
k_target = mod(k0 + q_index, L)
B0 = basis(L = L, N = N, k = k0)
Bq = basis(L = L, N = N, k = k_target)
Bfixed = basis(L = L, N = N)

h2 = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
H0 = trans_inv_operator(h2, 1:2, B0)
Hq = trans_inv_operator(h2, 1:2, Bq)
v0 = randn(MersenneTwister(123), ComplexF64, size(H0, 1))
energies, states, info = eigsolve(x -> H0 * x, v0, 1, :SR; ishermitian = true)
@assert info.converged >= 1
E0, ψ0 = first(energies), first(states)
residual = norm(H0 * ψ0 - E0 * ψ0)
@assert residual < 1e-10

# T moves site j to j+1. With T|k⟩ = exp(-2πim*k/L)|k⟩,
# the positive Fourier phase gives T*Szq*T⁻¹ = exp(-im*q)*Szq.
Szq = operator([cis(q * (j - 1)) * spin("z") / sqrt(L) for j in 1:L], Bfixed)
ϕq = transition_action(Szq, Bq, B0, ψ0)

spectrum = eigen(Hermitian(Array(Hq)))
frequencies = spectrum.values .- E0
weights = abs2.(spectrum.vectors' * ϕq)
integrated_weight = sum(weights)
@assert isapprox(integrated_weight, norm(ϕq)^2; atol = 1e-12, rtol = 0)

# Check the transferred state and spectrum against the entire fixed-N space.
E_src = symmetrizer(DoubleBasis(Bfixed, B0))
E_dst = symmetrizer(DoubleBasis(Bfixed, Bq))
ϕ_fixed = Szq * (E_src * ψ0)
@assert norm(ϕ_fixed) > 1e-6
@assert norm(E_dst * ϕq - ϕ_fixed) < 1e-10

Hfixed = trans_inv_operator(h2, 1:2, Bfixed)
reference = eigen(Hermitian(Array(Hfixed)))
@assert isapprox(E0, first(reference.values); atol = 1e-10, rtol = 0)
reference_weights = abs2.(reference.vectors' * ϕ_fixed)

# At an exactly degenerate energy, the sum over its eigenspace is the line weight.
function visible_lines(frequencies, weights; atol = 1e-10)
    lines = Tuple{Float64, Float64}[]
    for (ω, weight) in zip(frequencies, weights)
        if !isempty(lines) && abs(ω - last(lines)[1]) < atol
            energy, total = last(lines)
            lines[end] = (energy, total + weight)
        else
            push!(lines, (ω, weight))
        end
    end
    filter(line -> line[2] > atol, lines)
end

lines = visible_lines(frequencies, weights)
reference_lines = visible_lines(reference.values .- E0, reference_weights)
@assert length(lines) == length(reference_lines)
for ((ω, weight), (ω_ref, weight_ref)) in zip(lines, reference_lines)
    @assert isapprox(ω, ω_ref; atol = 1e-10, rtol = 0)
    @assert isapprox(weight, weight_ref; atol = 1e-10, rtol = 0)
end

println("q/π = ", q / π, ", target momentum label = ", k_target)
println("Ground-state energy = ", E0)
println("Ground-state residual norm = ", residual)
println("Integrated weight = ", integrated_weight)
println("ω                 weight")
for (ω, weight) in lines
    println(ω, "    ", weight)
end
