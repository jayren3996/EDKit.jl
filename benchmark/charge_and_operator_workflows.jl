# Run against each checkout with the same Julia/BLAS thread counts.
using EDKit, LinearAlgebra, SparseArrays, Random
include("measure.jl")

function benchmark_spectra(rng)
    for (label, b, sites) in (
        ("half-filled binary, L=20", SpinlessFermionBasis(L=20,N=10), 1:10),
        ("spin-1 k=1, disconnected cut", basis(L=10,base=3,N=10,k=1), [1,3,4,6,8]),
        ("number superposition, L=12", SpinlessFermionBasis(L=12,N=[4,6]), 1:6),
        ("dilute binary, L=36", SpinlessFermionBasis(L=36,N=1), 1:18),
        ("four particles, 12:12 cut", SpinlessFermionBasis(L=24,N=4), 1:12),
        ("four particles, 6:18 cut", SpinlessFermionBasis(L=24,N=4), [18,15,12,9,6,3]),
        ("wide one-particle cut", SpinlessFermionBasis(Int128; L=72,N=1), 1:2:71))
        x = normalize!(randn(rng, ComplexF64, size(b,1)))
        measure(() -> ent_S(x, sites, b), "entropy: $label"; samples=3)
    end
end

function benchmark_search(rng)
    for b in (ProjectedBasis(L=11,N=5), basis(L=12,N=6,k=1))
        h = spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz"))
        H = trans_inv_operator(h, 2, b)
        id = operator(spin("I"), [1], b)
        ops = [H, trans_inv_operator(spin("zz"), 2, b),
               trans_inv_operator(spin("zz"), [1,3], b),
               trans_inv_operator(spin((1.0,"xx"),(1.0,"yy")), [1,3], b), id]
        measure(() -> conserved_operators(H, ops; exclude=[id]), "operator search, D=$(size(b,1))"; samples=3)
    end
    dense() = Matrix(Hermitian(randn(rng,120,120)))
    H, ops = dense(), [dense() for _ in 1:6]
    measure(() -> conserved_operators(H, ops), "operator search, dense matrices"; samples=3)
    S, Q = sparse(H), sparse.(ops)
    measure(() -> conserved_operators(S, Q), "operator search, fully populated CSC"; samples=3)
end

function main()
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, ", Julia threads ", Threads.nthreads(), ", BLAS threads 1")
    rng = MersenneTwister(1234)
    benchmark_spectra(rng)
    benchmark_search(MersenneTwister(143))
    for (name, sectors, small) in (("even", collect(0:2:20), true), ("scan", collect(6:12), false), ("dilute", [1,2], true))
        measure(() -> SpinlessFermionBasis(L=20,N=sectors,small_N=small,threaded=false),
                "multisector, L=20, $name")
    end
    b = SpinlessFermionBasis(L=56,N=2,threaded=false)
    for op in ("+-","nn")
        measure(() -> trans_inv_fermion_operator(op, [2,1], b), "translated $op, L=56")
    end
end

main()
