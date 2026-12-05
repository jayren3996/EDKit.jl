using EDKit, LinearAlgebra, Random, SparseArrays
using KrylovKit: eigsolve

L = 12
B = basis(L = L, N = L ÷ 2, k = 0)
h2 = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
H = trans_inv_operator(h2, 1:2, B)

v0 = randn(MersenneTwister(123), ComplexF64, size(H, 1))
energies, states, info = eigsolve(x -> H * x, v0, 1, :SR; ishermitian = true)
@assert info.converged >= 1

E0, ψ0 = first(energies), first(states)
residual = norm(H * ψ0 - E0 * ψ0)
@assert residual < 1e-10

# Small-system checks for the matrix-free and sparse routes.
H_sparse = sparse(H)
@assert norm(H_sparse * ψ0 - E0 * ψ0) < 1e-10
@assert isapprox(E0, eigmin(Hermitian(Array(H))); atol = 1e-10, rtol = 0)

println("Ground-state energy = ", E0)
println("Residual norm = ", residual)
