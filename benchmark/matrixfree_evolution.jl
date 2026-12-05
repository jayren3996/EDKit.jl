# Run the same script against two checkouts to compare the public workflows:
# julia --project=/path/to/checkout --threads=1 benchmark/matrixfree_evolution.jl
using EDKit, LinearAlgebra, Printf, Random, SparseArrays, Statistics

const XXZ = spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz"))
const EVOLUTION_TIMES = [0.05, 0.1, 0.2]
const EVOLUTION_OPTIONS = (tol=1e-10, m_init=12, m_max=30)

function field_chain(L)
    B = TensorBasis(; L)
    bonds = [[i, mod1(i + 1, L)] for i in 1:L]
    sites = [[i] for i in 1:L]
    fields = [spin((0.35cos(i), "x"), (0.21sin(i), "z")) for i in 1:L]
    operator(vcat(fill(XXZ, L), fields), vcat(bonds, sites), B)
end

function spin1_chain(L)
    B = TensorBasis(; L, base=3)
    x = [0 1 0; 1 0 1; 0 1 0] / sqrt(2)
    z = Diagonal([1., 0., -1.])
    bond = kron(x, x) + 0.7kron(z, z)
    trans_inv_operator(bond, 1:2, B) + trans_inv_operator(0.2x, [1], B)
end

function momentum_spin1_chain(L)
    B = basis(; L, base=3, N=L, k=1)
    raise = sqrt(2) * [0. 1. 0.; 0. 0. 1.; 0. 0. 0.]
    lower = raise'
    z = Diagonal([1., 0., -1.])
    bond = (kron(raise, lower) + kron(lower, raise)) / 2 + 0.7kron(z, z)
    trans_inv_operator(bond, 1:2, B)
end

function lattice_xxz(Lx, Ly)
    L = Lx * Ly
    sites = [(x, y) for y in 0:Ly-1 for x in 0:Lx-1]
    translate(dx, dy) = [mod(x + dx, Lx) + Lx * mod(y + dy, Ly) + 1 for (x, y) in sites]
    tx, ty = translate(1, 0), translate(0, 1)
    B = basis(; L, N=L÷2, symmetries=[(tx, 1), (ty, 1)])
    bonds = vcat([[j, tx[j]] for j in 1:L], [[j, ty[j]] for j in 1:L])
    operator(vcat(fill(XXZ, L), fill(0.65XXZ, L)), bonds, B)
end

function mixed_chain(cells)
    B = MixedTensorBasis(; dims=repeat([2, 3], cells))
    x2 = [0. 1.; 1. 0.]
    x3 = [0. 1. 0.; 1. 0. 1.; 0. 1. 0.]
    z2, z3 = Diagonal([1., -1.]), Diagonal([1., 0., -1.])
    left = kron(x2, x3) + 0.7kron(z2, z3)
    right = 0.6kron(x3, x2) + 0.3kron(z3, z2)
    bonds = [[i, mod1(i + 1, 2cells)] for i in 1:2cells]
    operator([isodd(i) ? left : right for i in 1:2cells], bonds, B)
end

function sample(f; calls=1, samples=3)
    f()
    times, bytes = Float64[], Int[]
    for _ in 1:samples
        GC.gc()
        result = @timed for _ in 1:calls
            f()
        end
        push!(times, result.time / calls)
        push!(bytes, result.bytes ÷ calls)
    end
    (time=median(times), bytes=median(bytes))
end

function apply_row(label, A, x, y)
    stats = sample(() -> mul!(y, A, x); calls=5)
    @printf("  %-26s %10.3f ms %12.0f bytes allocated\n", label, 1e3stats.time, stats.bytes)
end

function evolve_row(label, A, x)
    evolve() = timeevolve(A, x, EVOLUTION_TIMES; EVOLUTION_OPTIONS..., return_diagnostics=true)
    result, diag = evolve()
    stats = sample(evolve)
    @printf("  %-26s %10.3f ms %12.0f bytes allocated %5d matvecs\n",
            label, 1e3stats.time, stats.bytes, diag.matvecs)
    result
end

function benchmark_case(label, H)
    x = normalize!(randn(MersenneTwister(1234), ComplexF64, size(H, 2)))
    y = similar(x)
    EDKit.clear_sparse_cache!()
    S = sparse(H)
    println("\n", label, " | dim=", length(x), " | CSC nnz=", nnz(S))
    stats = sample(() -> sparse(H))
    @printf("  %-26s %10.3f ms %12.0f bytes allocated %12d bytes retained\n",
            "sparse(H)", 1e3stats.time, stats.bytes, Base.summarysize(S))
    apply_row("mul!(y, H, x)", H, x, y)
    @assert y ≈ S * x
    apply_row("mul!(y, CSC, x)", S, x, y)
    if isdefined(EDKit, :matrixfree)
        prepare = getfield(EDKit, :matrixfree)
        A = prepare(H)
        stats = sample(() -> prepare(H))
        extra = Base.summarysize((H, A)) - Base.summarysize(H)
        @printf("  %-26s %10.3f ms %12.0f bytes allocated %12d bytes retained\n",
                "matrixfree(H)", 1e3stats.time, stats.bytes, extra)
        println("  prepared type: ", typeof(A))
        apply_row("mul!(y, matrixfree(H), x)", A, x, y)
        @assert y ≈ S * x
    end
    cache = sample(() -> KrylovEvolutionCache(H, x; EVOLUTION_OPTIONS...))
    @printf("  %-26s %10.3f ms %12.0f bytes allocated\n",
            "KrylovEvolutionCache(H, x)", 1e3cache.time, cache.bytes)
    observed = evolve_row("timeevolve(H, ...)", H, x)
    expected = evolve_row("timeevolve(CSC, ...)", S, x)
    csc_total = sample(() -> timeevolve(sparse(H), x, EVOLUTION_TIMES;
                                      EVOLUTION_OPTIONS..., return_diagnostics=true))
    @printf("  %-26s %10.3f ms %12.0f bytes allocated\n",
            "timeevolve(sparse(H), ...)", 1e3csc_total.time, csc_total.bytes)
    err = maximum(i -> norm(view(observed, :, i) - view(expected, :, i)), axes(observed, 2))
    @printf("  maximum state error vs CSC %10.3e\n", err)
    @assert err ≤ 1e-9
end

function main()
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, " | Julia threads: ", Threads.nthreads(), " | BLAS threads: 1")
    println("Source: ", pathof(EDKit))
    println("Times are medians of three warmed samples. Construction excludes creating H.")
    println("Retained bytes count CSC storage or additional storage beyond H for matrixfree(H).")
    cases = [
        "Spin-1/2 XXZ with site-dependent fields, L=16" => () -> field_chain(16),
        "Spin-1 chain with transverse field, L=9" => () -> spin1_chain(9),
        "Spin-1/2 XXZ at half filling, L=18" =>
            () -> trans_inv_operator(XXZ, 1:2, basis(; L=18, N=9)),
        "Periodic Hubbard at fixed (N↑, N↓), L=8" =>
            () -> hubbard(SpinfulFermionBasis(; L=8, N=(4, 4)); U=3.0, boundary=:periodic),
        "Spin-1/2 XXZ at half filling and k=1, L=18" =>
            () -> trans_inv_operator(XXZ, 1:2, basis(; L=18, N=9, k=1)),
        "Anisotropic XXZ torus at half filling and k=(1,1), 4×4" => () -> lattice_xxz(4, 4),
        "Alternating two- and three-level sites, L=10" => () -> mixed_chain(5),
        "Spin-1 XXZ at fixed charge and k=1, L=9" => () -> momentum_spin1_chain(9),
    ]
    case_filter = isempty(ARGS) ? "" : only(ARGS)
    selected = filter(case -> occursin(case_filter, first(case)), cases)
    isempty(selected) && error("No benchmark matched '$case_filter'.")
    for (label, build) in selected
        benchmark_case(label, build())
    end
end

main()
