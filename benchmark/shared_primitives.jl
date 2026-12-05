# julia --project=/path/to/checkout --threads=1 benchmark/shared_primitives.jl
using EDKit, LinearAlgebra, SparseArrays, Random

include("measure.jl")

function main()
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, ", Julia threads ", Threads.nthreads(), ", BLAS threads 1")
    rng = MersenneTwister(419)
    h = spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz"))
    for (name, b) in (("parity", ParityBasis(L=16, N=8, p=1, threaded=false)),
                      ("translation/parity", TranslationParityBasis(L=16, N=8, p=1, k=0, threaded=false)))
        H = trans_inv_operator(h, 2, b)
        x = randn(rng, ComplexF64, size(b, 1))
        measure(() -> sparse(H), "$name sparse assembly")
        measure(() -> EDKit.basis_embedding(b), "$name embedding")
        measure(() -> EDKit.schmidt(x, 1:8, b), "$name half-cut Schmidt matrix")
    end

    measure(() -> ProjectedBasis(L=22, N=11, threaded=false), "half-filled basis, L=22")
    measure(() -> SpinlessFermionBasis(L=20, threaded=false), "unrestricted spinless basis, L=20")
    dilute = ProjectedBasis(L=20, N=1, threaded=false)
    measure(() -> EDKit.basis_embedding(dilute), "one-charge embedding, L=20")

    b = basis(L=16, N=8, k=1, threaded=false)
    x = randn(rng, ComplexF64, size(b, 1))
    O = DoubleBasis(ProjectedBasis(L=16, N=8, threaded=false), b)
    measure(() -> O(x), "momentum to charge vector")
    measure(() -> symmetrizer(O), "momentum to charge matrix")
    measure(() -> rdm(x, 4:9, b), "momentum interior-cut RDM")
    mixed = MixedTensorBasis(dims=repeat([2,3], 6))
    v = randn(rng, ComplexF64, size(mixed, 1))
    measure(() -> EDKit.schmidt(v, [2,4,5,6,9], mixed), "mixed-site Schmidt matrix")
    measure(() -> rdm(v, 1:5, mixed), "mixed-site RDM")

    energies = cumsum(rand(rng, 200_000))
    measure(() -> gapratio(energies), "adjacent gap ratios")
    measure(() -> meangapratio(energies), "mean adjacent gap ratio")
end

main()
