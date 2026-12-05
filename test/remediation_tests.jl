# Regression tests for the 0.6.0 review-remediation roadmap.
# Self-runnable (`julia --project test/remediation_tests.jl`) and included by runtests.jl.
using EDKit, Test, LinearAlgebra, SparseArrays

@testset "abelian-1: fixed N + inversion off half-filling errors" begin
    # Global spin-flip maps the N sector to the L-N sector. Off half-filling the
    # requested symmetry sector is empty/ill-defined and must error, not silently
    # return an incomplete basis.
    @test_throws ErrorException basis(L=6, N=2, z=1)
    @test_throws ErrorException basis(L=6, N=2, z=-1)
    # A custom inversion generator (flip all sites) off half-filling also errors.
    @test_throws ErrorException basis(L=6, N=2, symmetries=[(collect(1:6), 0, trues(6))])
    # Half-filling remains valid and builds a non-empty basis.
    B = basis(L=6, N=3, z=1)
    @test size(B, 1) > 0
end

@testset "productstate: normalized state and physical sector weights" begin
    L = 4
    v = [0, 0, 0, 1]
    full = TensorBasis(; L)
    q = productstate(v, full)
    @test eltype(q) == Float64
    @test q == [0, 1, zeros(14)...]

    for makebasis in (basis, TranslationalBasis)
        weights = Float64[]
        for k in 0:L-1
            B = makebasis(; L, k)
            E = symmetrizer(DoubleBasis(full, B))
            projected = productstate(v, B; normalize=false)
            prepared = productstate(v, B)
            @test eltype(prepared) == float(eltype(B))
            @test projected ≈ E' * q
            @test norm(projected) ≈ 1 / sqrt(L)
            @test prepared ≈ normalize(projected)
            push!(weights, norm(projected)^2)
            # A nonrepresentative configuration exercises the complex bra phase.
            shifted = [1, 0, 0, 0]
            @test productstate(shifted, B; normalize=false) ≈
                E' * productstate(shifted, full)
            if k == 1
                j = findfirst(!iszero, projected)
                @test productstate(shifted, B; normalize=false)[j] ≈ -im / sqrt(L)
            end
        end
        @test sum(weights) ≈ 1
    end

    Bp = basis(; L, N=2)
    @test_throws ErrorException productstate(v, Bp)
    @test iszero(productstate(v, Bp; normalize=false))
    @test_throws ArgumentError productstate([0, 0, 0, 2], full)
    @test_throws DimensionMismatch productstate([0], full)
    @test productstate([1, 2], MixedTensorBasis(dims=[2, 3])) == [0, 0, 0, 0, 0, 1]
end

# ---------------------------------------------------------------------------
# Phase 2 — integer-width sweep
# ---------------------------------------------------------------------------

@testset "bug-1/2/3: index capacity guard errors instead of silent overflow" begin
    # bug-1: Int32 + base>2 overflows the index type -> must error, not store wrapped reps.
    @test_throws ErrorException ProjectedBasis(Int32; L=20, N=0, base=3)
    @test_throws ErrorException basis(Int32; L=20, N=0, base=3)
    # bug-2: base=2 at L=63 overflowed the Gosper enumerator to an empty basis -> must error.
    @test_throws ErrorException ProjectedBasis(L=63, N=1, base=2)
    # bug-3: TensorBasis size overflowed to a negative value at L>=63 -> must error.
    @test_throws ErrorException TensorBasis(L=63, base=2)
    # Boundary positive: the largest valid base-2 Int64 size (L=62) still constructs.
    Bok = ProjectedBasis(L=62, N=1, base=2)
    @test size(Bok, 1) == 62
    # Ordinary small cases are unaffected.
    @test size(TensorBasis(L=10, base=2), 1) == 1024
    @test size(ProjectedBasis(L=8, N=4, base=2), 1) == binomial(8, 4)
end

@testset "abelian-2: AbelianBasis works with a non-default index dtype" begin
    # Int64 reference (half-filling, with translation symmetry).
    B64 = basis(L=6, N=3, k=0)
    # Same basis with a narrow index type must construct, not MethodError.
    B32 = basis(Int32; L=6, N=3, k=0)
    @test size(B32, 1) == size(B64, 1)
    @test eltype(B32.I) == Int32
    # Spectra agree: build the same Hamiltonian on both and compare sorted eigenvalues.
    mat = [1.0 0 0 0; 0 -1 2 0; 0 2 -1 0; 0 0 0 1]   # Heisenberg bond (XXZ-like) on 2 sites
    E64 = trans_inv_operator(mat, 2, B64) |> Array |> Hermitian |> eigvals
    E32 = trans_inv_operator(mat, 2, B32) |> Array |> Hermitian |> eigvals
    @test E32 ≈ E64
    # A non-default dtype also works on a base>2, no-symmetry-cap small case.
    B32b = basis(Int32; L=4, base=3, k=0)
    @test size(B32b, 1) > 0
end

@testset "parityflip-3 / sweep: symmetry bases guard index overflow" begin
    @test_throws ErrorException FlipBasis(L=63, p=1)
    @test_throws ErrorException ParityBasis(L=63, p=1)
    @test_throws ErrorException ParityFlipBasis(L=63, p=1, z=1)
    @test_throws ErrorException TranslationalBasis(L=63, k=0)
    # Small valid cases still construct.
    @test size(FlipBasis(L=6, p=1), 1) > 0
    @test size(TranslationalBasis(L=6, k=0), 1) > 0
end

# ---------------------------------------------------------------------------
# Phase 3 — eltype-correctness sweep
# ---------------------------------------------------------------------------

@testset "parityflip-1: Parity/Flip/ParityFlip have real eltype and type-stable index" begin
    L = 6
    @test eltype(ParityBasis(L=L, p=1)) == Float64
    @test eltype(FlipBasis(L=L, p=1)) == Float64
    @test eltype(ParityFlipBasis(L=L, p=1, z=1)) == Float64
    # index must be type-stable: returns a concrete Float64 tuple, not a Union with ComplexF64.
    for B in (ParityBasis(L=L, p=1), FlipBasis(L=L, p=1), ParityFlipBasis(L=L, p=1, z=1))
        r = @inferred EDKit.index(B, collect(zeros(Int, L)))
        @test r isa Tuple{Float64, <:Integer}
    end
end

@testset "abelian-5: real AbelianBasis sectors are Float64 and preserve spectrum" begin
    L = 6
    # Real-character sectors -> Float64; genuine momentum stays ComplexF64.
    @test eltype(basis(L=L, k=0)) == Float64
    @test eltype(basis(L=L, p=1)) == Float64
    @test eltype(basis(L=L, p=-1)) == Float64
    @test eltype(basis(L=L, z=-1)) == Float64
    @test eltype(basis(L=L, k=0, p=-1)) == Float64
    @test eltype(basis(L=L, k=1)) == ComplexF64

    # A real, reflection-symmetric Hamiltonian assembles real on a real sector,
    # and the parity sectors still partition the full spectrum (no value corruption).
    hmat = [1.0 0 0 0; 0 -1 2 0; 0 2 -1 0; 0 0 0 1]   # swap-symmetric real 2-site term
    Bp = basis(L=L, p=1)
    Hp = trans_inv_operator(hmat, 2, Bp) |> Array
    @test eltype(Hp) == Float64

    Efull = trans_inv_operator(hmat, 2, TensorBasis(L=L)) |> Array |> Hermitian |> eigvals
    Epar = Float64[]
    for s in (1, -1)
        append!(Epar, trans_inv_operator(hmat, 2, basis(L=L, p=s)) |> Array |> Hermitian |> eigvals)
    end
    @test sort(Epar) ≈ sort(Efull)
end

# ---------------------------------------------------------------------------
# Phase 4 — cached-sparse wiring
# ---------------------------------------------------------------------------

@testset "operator-2: matrix mul! consults the sparse cache" begin
    L = 6
    B = basis(L=L, N=3)
    H = trans_inv_operator([1.0 0 0 0; 0 -1 2 0; 0 2 -1 0; 0 0 0 1], 2, B)
    d = size(H, 1)
    T = promote_type(eltype(H), Float64)
    X = randn(T, d, 4)
    Yref = Array(H) * X

    clear_sparse_cache!()
    # Uncached path stays correct (regression guard): 3-arg overwrites, 5-arg scales.
    Y3 = ones(T, d, 4); mul!(Y3, H, X);          @test Y3 ≈ Yref
    Y5 = randn(T, d, 4); mul!(Y5, H, X, 2.0, 0.0); @test Y5 ≈ 2 .* Yref

    # Cached path gives identical results.
    sparse!(H)
    Yc3 = ones(T, d, 4); mul!(Yc3, H, X);          @test Yc3 ≈ Yref
    Yc5 = randn(T, d, 4); mul!(Yc5, H, X, 2.0, 0.0); @test Yc5 ≈ 2 .* Yref

    # Prove mul! actually READS the cache: poison the cached matrix and observe
    # the result change (matrix-free would ignore the poisoned entry).
    Sorig = EDKit._cached_sparse(H)
    EDKit._SPARSE_CACHE[H] = 3 .* Sorig
    Yp = zeros(T, d, 4); mul!(Yp, H, X);  @test Yp ≈ 3 .* Yref
    x = X[:, 1]
    y = ones(T, d)
    mul!(y, H, x)
    @test y ≈ 3 .* Yref[:, 1]
    @test H * x ≈ y
    @test EDKit.mul(H, x) ≈ y
    Hcopy = operator(copy.(H.M), H.I, B)
    @test EDKit._cached_sparse(Hcopy) === nothing
    @test Hcopy * x ≈ Yref[:, 1]
    sparse!(H)
    @test H * x ≈ Yref[:, 1]
    clear_sparse_cache!()
end

# ---------------------------------------------------------------------------
# Phase 5 — long-tail correctness bugs
# ---------------------------------------------------------------------------

@testset "trans-1: order() returns the orbit size L/a" begin
    @test EDKit.order(TranslationalBasis(L=6, k=0, a=1)) == 6           # unchanged at a=1
    @test EDKit.order(TranslationalBasis(L=6, k=0, a=2)) == 3           # was 6
    @test EDKit.order(TranslationalBasis(L=6, k=0, a=3)) == 2           # was 6
    @test EDKit.order(TranslationParityBasis(L=6, k=0, p=1, a=2)) == 6  # 2*ncycle, was 12
    @test EDKit.order(TranslationFlipBasis(L=6, k=0, p=1, a=2)) == 6    # 2*ncycle, was 12
end

@testset "abelian-3: 2-arg index does not mutate the shared odometer" begin
    B = basis(L=8, k=1)                       # momentum sector with a non-trivial odometer
    s_before = copy(B.G.s)
    for _ in 1:50
        EDKit.index(B, rand(0:1, 8))
    end
    @test B.G.s == s_before                   # shared B.G must be left untouched (thread-safe)
    # And it still returns the same coefficient/index as the workspace-threaded internal call.
    dgt = rand(0:1, 8)
    @test EDKit.index(B, dgt) == EDKit.index(B, dgt, EDKit._shallow_workspace(B.G))
end

@testset "schmidt-1/2: Renyi entropy respects cutoff and normalizes" begin
    # schmidt-1: a noise eigenvalue below the cutoff is dropped (was ignored entirely).
    s = [0.25, 0.25, 0.25, 0.25, 1e-8]
    @test EDKit.entropy(s, α=0.5, cutoff=1e-6) ≈ log(4)
    # schmidt-2: unnormalized input is normalized before the Renyi formula.
    @test EDKit.entropy([0.5, 0.5, 0.5, 0.5], α=2) ≈ log(4)
end

@testset "expm-1: scaling-and-squaring is accurate at large norm" begin
    A = [0.0 5.0; -5.0 0.0]                    # ‖A‖ ≈ 5, where degree-10 Taylor diverges
    @test EDKit.expm(A) ≈ exp(A)
    M = randn(4, 4); B = 3 .* (M - M')         # antisymmetric, larger norm
    @test EDKit.expm(B) ≈ exp(B)
    v = randn(4)
    @test EDKit.expv(B, v) ≈ exp(B) * v
    V = hcat(v, reverse(v))
    @test EDKit.expv(B, V; λ=0.1im) ≈ exp(0.1im * B) * V

    n = 20_000
    rates = range(-3.0, 3.0; length=n)
    A_sparse = spdiagm(0 => collect(rates))
    @test EDKit.expv(A_sparse, ones(n); λ=0.5) ≈ exp.(0.5 .* rates)
end

@testset "gapratio-1: sorting + degeneracy handling" begin
    @test gapratio([3.0, 1.0, 2.0]; sorted=false) == gapratio([1.0, 2.0, 3.0])
    r = gapratio([1.0, 1.0, 1.0, 2.0])               # 0/0 at the triple-degenerate gap
    @test isnan(r[1]) && r[2] == 0.0                 # was 1.0 / 0.0 (wrong)
    @test !isnan(meangapratio([1.0, 1.0, 1.0, 2.0])) # NaNs filtered out
end

@testset "operator-6: support dedup sums duplicate terms" begin
    X = [0.0 1.0; 1.0 0.0]
    op = operator([X, 2 .* X], [[1], [1]], TensorBasis(L=4))
    ref = operator([3 .* X], [[1]], TensorBasis(L=4))
    @test Array(op) ≈ Array(ref)
end

@testset "bug-4: change! accepts mismatched integer types for ind/base" begin
    dgt = zeros(Int32, 4)
    EDKit.change!(dgt, 6; base=2)     # ind::Int64, dgt::Int32 (was a MethodError)
    @test dgt == [0, 1, 0, 1]
    dgt3 = zeros(Int32, 3)
    EDKit.change!(dgt3, 9; base=3)    # base::Int64 (decimal 8 -> base-3 digits 0,2,2)
    @test dgt3 == [0, 2, 2]
end

@testset "parityflip-4: copy methods for parity/flip bases" begin
    for b in (ParityBasis(L=4, p=1), FlipBasis(L=4, p=1), ParityFlipBasis(L=4, p=1, z=1))
        c = copy(b)
        @test c.I === b.I            # representative list shared
        @test c.dgt !== b.dgt        # buffer independent
        @test c.dgt == b.dgt
    end
end

@testset "parityflip-2: non-invariant predicate rejects broken orbits" begin
    f = dgt -> dgt[1] == 0
    # Flip maps dgt[1]=0 -> 1 for every state, so NO orbit is f-closed -> empty
    # (was over-counted to 8 before the partner re-check).
    @test size(FlipBasis(L=4, p=1, f=f), 1) == 0
    @test size(FlipBasis(L=4, p=-1, f=f), 1) == 0
    # ParityFlip: the flip component still breaks every orbit -> empty (was 6).
    @test size(ParityFlipBasis(L=4, p=1, z=1, f=f), 1) == 0
    # Reflection CAN fix an f-state (palindrome-like), so the parity basis keeps
    # exactly the f-closed orbits -- not over-counted (was 7). The p=±1 sectors
    # span the 4 configs with dgt[1]==0 & dgt[end]==0.
    @test size(ParityBasis(L=4, p=1, f=f), 1) == 3
    @test size(ParityBasis(L=4, p=-1, f=f), 1) == 1
    # An invariant predicate is unaffected (sanity).
    @test size(FlipBasis(L=4, p=1, f=dgt->true), 1) > 0
end

# ---------------------------------------------------------------------------
# Phase 6 — optimizations
# ---------------------------------------------------------------------------

@testset "optimization-1: bounded base>2 enumeration matches full scan" begin
    # The small_N (combinatorial) and full-scan paths must build the identical basis.
    for (L, N, base) in [(4, 4, 3), (5, 6, 3), (4, 5, 4), (3, 4, 5)]
        a = sort(ProjectedBasis(L=L, N=N, base=base, small_N=true).I)
        b = sort(ProjectedBasis(L=L, N=N, base=base, small_N=false).I)
        @test a == b
    end
    # Translational fixed-N path likewise unchanged vs full scan.
    for (L, N, base) in [(4, 4, 3), (6, 6, 3)]
        a = sort(TranslationalBasis(L=L, N=N, k=0, base=base, small_N=true).I)
        b = sort(TranslationalBasis(L=L, N=N, k=0, base=base, small_N=false).I)
        @test a == b
    end
end

@testset "linearmap-1: basis_embedding/symmetrizer are sparse and correct" begin
    B = basis(L=6, k=0)
    E = EDKit.basis_embedding(B)
    @test issparse(E)
    @test size(E) == (2^6, size(B, 1))
    Bfull = TensorBasis(L=6)
    D = DoubleBasis(B, Bfull)
    S = symmetrizer(D)
    @test issparse(S)
    v = randn(ComplexF64, size(Bfull, 1))
    @test S * v ≈ D(v)                         # symmetrizer matrix == matrix-free action
end

@testset "te-1: defect-monitor interval stays fully resolved" begin
    # Large spectral spread → the candidate interval enters the sample-cap regime.
    N, W = 200, 60.0
    λvec = collect(range(-W, W; length=N))
    H = Diagonal(λvec)
    ψ0 = ComplexF64[cis(0.37k) / sqrt(N) for k in 1:N]   # deterministic, normalized
    cache = KrylovEvolutionCache(H, ψ0; tol=1e-10, m_init=30, m_max=30)
    ω = cache.λ[end] - cache.λ[1]

    # The fix: the candidate interval is shrunk (not the sampling under-resolved)
    # when full resolution would exceed the cap, so the returned sampling always
    # resolves the returned interval at the safety-factor-4 Nyquist rate.
    for τ in (0.05, 1.0, 5.0, 50.0, 500.0, 5000.0)
        n, τeff = EDKit._resolved_interval(cache, Float64(τ))
        @test 0 < τeff ≤ τ + 1e-9                       # never grows the interval
        @test n ≤ EDKit._MONITOR_SAMPLE_CAP             # sample count stays bounded
        @test n ≥ ceil(Int, 4 * ω * τeff / π) + 1       # never under-resolved
    end
    @test EDKit._resolved_interval(cache, 0.01)[2] == 0.01   # small intervals pass through

    # End-to-end: deep cap regime (ω·τ ≈ 4800) stays within a small multiple of tol.
    tol = 1e-9
    ψ = timeevolve(H, ψ0, 40.0; tol=tol, m_init=24, m_max=24, extend_basis=false)
    @test norm(ψ - cis.(-40.0 .* λvec) .* ψ0) < 50 * tol
end
