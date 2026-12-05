@testset "Linear Maps And Algorithms" begin
    L = 4
    N = 2

    Bfull = TensorBasis(L = L, base = 2)
    ψfull = randn(ComplexF64, size(Bfull, 1))
    T = DoubleBasis(Bfull, Bfull)
    Sfull = symmetrizer(T)
    @test Sfull * ψfull ≈ ψfull
    @test Sfull ≈ Matrix{ComplexF64}(I, size(Bfull, 1), size(Bfull, 1))

    Bpar = ParityBasis(L = L, p = 1, base = 2)
    Tpar = DoubleBasis(Bpar, Bfull)
    Ppar = sector_embedding(Bpar)
    Spar = symmetrizer(Tpar)
    @test Spar ≈ Ppar'
    @test Tpar(ψfull) ≈ Spar * ψfull

    ψproj = Ppar * (Spar * ψfull)
    @test ψproj ≈ Ppar * (Ppar' * ψfull)

    bases = [
        ("tensor", TensorBasis(L = L, base = 2), randn(ComplexF64, size(Bfull, 1))),
        ("projected", ProjectedBasis(L = L, N = N, base = 2, threaded = false), randn(ComplexF64, binomial(L, N))),
        ("abelian", basis(L = L, N = N, k = 0, p = 1, base = 2, threaded = false), nothing),
        ("parity", ParityBasis(L = L, p = 1, base = 2, threaded = false), nothing),
        ("flip", FlipBasis(L = L, p = 1, N = N, base = 2, threaded = false), nothing),
        ("parity-flip", ParityFlipBasis(L = L, p = 1, z = 1, N = N, base = 2, threaded = false), nothing),
        ("translation", TranslationalBasis(L = L, k = 0, N = N, base = 2, threaded = false), nothing),
        ("translation-parity", TranslationParityBasis(L = L, k = 0, p = 1, N = N, base = 2, threaded = false), nothing),
        ("translation-flip", TranslationFlipBasis(L = L, k = 0, p = 1, N = N, base = 2, threaded = false), nothing),
    ]
    bases = [(name, B, isnothing(v) ? randn(ComplexF64, size(B, 1)) : v) for (name, B, v) in bases]

    @testset "DoubleBasis fast action matches symmetrizer for all basis types" begin
        for (target_name, Btarget, _) in bases
            for (source_name, Bsource, v) in bases
                T = DoubleBasis(Btarget, Bsource)
                @test T(v) ≈ symmetrizer(T) * v atol = 1e-10 rtol = 1e-10
            end
        end
    end

    @test_throws ArgumentError DoubleBasis(TensorBasis(L = 3, base = 2), TensorBasis(L = 4, base = 2))
    @test_throws ArgumentError DoubleBasis(TensorBasis(L = 4, base = 2), TensorBasis(L = 4, base = 3))

    mat = rand(2, 2) |> Hermitian
    Hrect = trans_inv_operator(mat, 1, Tpar) |> Array
    @test size(Hrect) == (size(Bpar, 1), size(Bfull, 1))

    Bn = ProjectedBasis(L = L, N = N, base = 2, threaded = false)
    Bnp = ProjectedBasis(L = L, N = N + 1, base = 2, threaded = false)
    Tup = DoubleBasis(Bnp, Bn)
    Splus_rect = operator(fill(spin("+"), L), collect(1:L), Tup) |> Array
    Splus_full = operator(fill(spin("+"), L), collect(1:L), Bfull) |> Array
    Psrc = symmetrizer(DoubleBasis(Bn, Bfull))
    Ptgt = symmetrizer(DoubleBasis(Bnp, Bfull))
    @test size(Splus_rect) == (size(Bnp, 1), size(Bn, 1))
    @test Splus_rect ≈ Ptgt * Splus_full * Psrc'

    @testset "DoubleBasis between momentum sectors respects conservation" begin
        Bk0 = TranslationalBasis(L = L, k = 0, base = 2, threaded = false)
        Bk1 = TranslationalBasis(L = L, k = 1, base = 2, threaded = false)
        Tk01 = DoubleBasis(Bk1, Bk0)

        # Sizes for the rectangular inter-sector operator.
        @test size(Tk01) == (size(Bk1, 1), size(Bk0, 1))

        # A translation-invariant operator built on the DoubleBasis must
        # produce a zero matrix between distinct momentum sectors — this
        # is the defining physical property of momentum conservation.
        H_xx = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy")), 2, Tk01) |> Array
        @test size(H_xx) == (size(Bk1, 1), size(Bk0, 1))
        @test norm(H_xx) < 1e-12

        H_identity = trans_inv_operator(spin("I"), 1, Tk01)
        @test norm(Array(H_identity)) < 1e-12
        @test norm(sparse(H_identity)) < 1e-12

        # The diagonal-sector check guards against a degenerate "always zero"
        # DoubleBasis implementation: same operator on Tk00 = DoubleBasis(Bk0, Bk0)
        # must reproduce the within-sector operator and be non-zero.
        Tk00 = DoubleBasis(Bk0, Bk0)
        H_xx_00 = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy")), 2, Tk00) |> Array
        H_xx_within = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy")), 2, Bk0) |> Array
        @test H_xx_00 ≈ H_xx_within atol = 1e-12
        @test norm(H_xx_00) > 1e-6
    end

    @testset "Momentum-sector inter-block reconstruction matches ⟨k₁|H|k₀⟩" begin
        # Build the canonical momentum eigenstates |k, j⟩ in the full Hilbert
        # space, then verify that the symmetrizer-based reconstruction
        # Pk₁ * H * Pk₀' reproduces the exact ⟨k₁,p|H|k₀,j⟩ matrix element
        # for a single-site σ_x operator that violates translation symmetry.
        L_mom = 4
        Bfull_mom = TensorBasis(L = L_mom, base = 2)
        Bk0 = TranslationalBasis(L = L_mom, k = 0, base = 2, threaded = false)
        Bk1 = TranslationalBasis(L = L_mom, k = 1, base = 2, threaded = false)

        function momentum_state(Bk, j, Lloc)
            v = zeros(ComplexF64, 2^Lloc)
            rep = Bk.I[j] - 1
            mask = (1 << Lloc) - 1
            cur, n = rep, 1
            while true
                v[cur + 1] += Bk.C[n]
                cur = ((cur >> 1) | (cur << (Lloc - 1))) & mask
                cur == rep && break
                n += 1
            end
            v ./ norm(v)
        end

        σx_full = Array(operator(ComplexF64[0 1; 1 0], [1], Bfull_mom))
        ground = zeros(ComplexF64, size(Bk1, 1), size(Bk0, 1))
        for j in 1:size(Bk0, 1), p in 1:size(Bk1, 1)
            ψj = momentum_state(Bk0, j, L_mom)
            ψp = momentum_state(Bk1, p, L_mom)
            ground[p, j] = ψp' * σx_full * ψj
        end

        Pk0 = symmetrizer(DoubleBasis(Bk0, Bfull_mom))
        Pk1 = symmetrizer(DoubleBasis(Bk1, Bfull_mom))
        recon = Pk1 * σx_full * Pk0'
        @test recon ≈ ground atol = 1e-12
    end

    @testset "General operator action between bases" begin
        rng = stable_rng(81)
        Bk0 = TranslationalBasis(L = L, k = 0, base = 2, threaded = false)
        Bk1 = TranslationalBasis(L = L, k = 1, base = 2, threaded = false)
        Bn = ProjectedBasis(L = L, N = 2, base = 2, threaded = false)
        Bnp = ProjectedBasis(L = L, N = 3, base = 2, threaded = false)
        Bs = [Bfull, Bn, Bnp, Bk0, Bk1, Bpar,
              basis(L = L, k = 1, base = 2, threaded = false)]
        localmat = ComplexF64[1 2im; -im -1]
        H = operator([localmat, spin("XY")], [[1], [1, 2]], Bfull)
        Hfull = Array(H)
        for src in Bs, dst in Bs
            T = DoubleBasis(dst, src)
            input = randn(rng, ComplexF64, size(src, 1), 2)
            expected = sector_embedding(dst)' * Hfull * sector_embedding(src) * input
            @test transition_action(H, T, input) ≈ expected atol = 1e-10
            @test transition_action(H, T, input[:, 1]) ≈ expected[:, 1] atol = 1e-10
        end
        @testset "Construction uses the same physical block" begin
            blocks = ((Bk0, Bk0), (Bk1, Bk0), (Bk0, Bk1), (Bpar, Bpar),
                      (Bnp, Bn), (Bs[end], Bk1), (Bk0, Bfull), (Bfull, Bk1))
            for (dst, src) in blocks
                T = DoubleBasis(dst, src)
                block = operator(H.M, H.I, T)
                expected = sector_embedding(dst)' * Hfull * sector_embedding(src)
                @test Array(block) ≈ expected atol = 1e-12
                @test sparse(block) ≈ expected atol = 1e-12
                assert_mul_variants_match_dense(block, randn(rng, ComplexF64, size(src, 1)), expected)
                assert_mul_variants_match_dense(block, randn(rng, ComplexF64, size(src, 1), 2), expected)
            end
        end

        @test_throws DimensionMismatch transition_action(H, DoubleBasis(Bk1, Bk0), zeros(size(Bk0, 1) + 1))
        Hother = operator(spin("X"), [1], TensorBasis(L = L + 1))
        @test_throws ArgumentError transition_action(Hother, DoubleBasis(Bk1, Bk0), zeros(size(Bk0, 1)))

        # The stored basis does not constrain the physical terms of the action.
        Hsector = operator(localmat, [1], Bk0)
        v = randn(rng, ComplexF64, size(Bk0, 1))
        reference = sector_embedding(Bk1)' * Array(operator(localmat, [1], Bfull)) * sector_embedding(Bk0) * v
        @test transition_action(Hsector, DoubleBasis(Bk1, Bk0), v) ≈ reference atol = 1e-10

        Bmixed = MixedTensorBasis(dims = [2, 3])
        Hmixed = operator(reshape(collect(1.0:9.0), 3, 3), [2], Bmixed)
        vmixed = randn(rng, size(Bmixed, 1))
        @test transition_action(Hmixed, Bmixed, Bmixed, vmixed) ≈ Hmixed * vmixed
        @test Array(operator(Hmixed.M, Hmixed.I, DoubleBasis(Bmixed, Bmixed))) ≈ Array(Hmixed)

        # Translating fermions carries an occupation-dependent sign.
        signed = TranslationalFermionBasis(L=L, N=2, k=1, threaded=false)
        Ffull = Array(fermion_operator("+-", [1, 3], Bfull))
        Fsigned = fermion_operator("+-", [1, 3], signed)
        E = sector_embedding(signed)
        @test Array(Fsigned) ≈ E' * Ffull * E atol = 1e-12
    end

    @testset "Changing a translated term keeps the physical same-sector projection" begin
        Bk = TranslationalBasis(L=L, k=1, threaded=false)
        H = trans_inv_operator(spin("X"), 1, Bk)
        @test EDKit._preserves_site_permutations(H, Bk)
        H.M[1] = sparse(spin("Z"))
        @test !EDKit._preserves_site_permutations(H, Bk)
        E = sector_embedding(Bk)
        @test Array(H) ≈ E' * Array(operator(H.M, H.I, Bfull)) * E atol = 1e-12
    end

    @testset "Pure site permutations on a 4×3 torus" begin
        nx, ny = 4, 3
        sites = [(x, y) for y in 0:ny-1 for x in 0:nx-1]
        sx = [mod(x+1, nx) + nx*y + 1 for (x, y) in sites]
        sy = [x + nx*mod(y+1, ny) + 1 for (x, y) in sites]
        Ltorus = nx * ny
        source = basis(L=Ltorus, N=Ltorus÷2, symmetries=[(sx, 1), (sy, 1)])
        target = basis(L=Ltorus, N=Ltorus÷2, symmetries=[(sx, 0), (sy, 1)])
        full = TensorBasis(L=Ltorus)
        bonds = [[i, p[i]] for p in (sx, sy) for i in 1:Ltorus]
        heisenberg = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
        local_terms = fill(heisenberg, length(bonds))
        H = operator(local_terms, bonds, source)
        E = sparse(sector_embedding(source))
        Hfull = sparse(operator(local_terms, bonds, full))
        expected = E' * Hfull * E

        @test eltype(H) <: Complex
        @test EDKit._uses_representative(H, source, source)
        @test Array(H) ≈ expected
        @test sparse(H) ≈ expected
        rhs = randn(stable_rng(310), ComplexF64, size(H, 2), 3)
        assert_mul_variants_match_dense(H, rhs[:, 1], expected)
        assert_mul_variants_match_dense(H, rhs, expected)

        # Replacing a stored local matrix after the first action invalidates
        # the symmetry proof. The full projection still works in both blocks.
        H.M[1] = spin("ZZ")
        @test !EDKit._uses_representative(H, source, source)
        Hfull = sparse(operator(H.M, H.I, full))
        @test sparse(H) ≈ E' * Hfull * E
        @test H * rhs ≈ E' * Hfull * E * rhs

        block = operator(H.M, H.I, DoubleBasis(target, source))
        cross = sparse(sector_embedding(target))' * Hfull * E
        @test norm(cross) > 1e-6
        @test sparse(block) ≈ cross
        assert_mul_variants_match_dense(block, rhs, cross)

        single_axis = basis(L=Ltorus, N=Ltorus÷2, symmetries=[(sx, 1)])
        overlap = symmetrizer(DoubleBasis(single_axis, source))
        @test overlap ≈ sparse(sector_embedding(single_axis))' * E
    end

    @testset "Wide matrix action on a binary product basis" begin
        Lwide = 12
        H = operator(spin("X"), [Lwide], TensorBasis(L=Lwide))
        input = randn(stable_rng(311), ComplexF64, size(H, 2), 16)
        rhs = view(input, :, 1:2:16)
        rows = [xor(i - 1, 1) + 1 for i in axes(rhs, 1)]
        @test EDKit.mul(H, rhs) == rhs[rows, :]
        @test size(EDKit.mul(H, view(input, :, 1:0))) == (size(H, 1), 0)
    end

    @testset "Sparse assembly of an explicit long local fermion matrix" begin
        Lhop = 12
        B = SpinlessFermionBasis(L=Lhop, N=2)
        H = operator(fermion("+-", Lhop), collect(1:Lhop), B)
        @test EDKit._sparse_triplet_sizehint(H) == size(H, 2)
        S = sparse(H)
        @test nnz(S) == Lhop - 2
        @test nonzeros(S) == fill(-1.0, Lhop - 2)
    end

    @testset "Rectangular adjoint reverses source and target" begin
        vacuum = SpinlessFermionBasis(L=3, N=0)
        particle = SpinlessFermionBasis(L=3, N=1)
        create = fermion_operator("+", [2], DoubleBasis(particle, vacuum))
        destroy = create'
        @test size(create) == (3, 1)
        @test size(destroy) == (1, 3)
        @test norm(Array(create)) ≈ 1
        @test Array(destroy) ≈ Array(create)'
        @test Array(destroy') ≈ Array(create)
        x = ComplexF64[1+im]
        y = ComplexF64[2, 1-im, 1+im]
        @test dot(y, create * x) ≈ dot(destroy * y, x)
        @test_throws ArgumentError create + destroy
    end

    @testset "DoubleBasis symmetrizer is physically correct on momentum sectors" begin
        # The earlier test `T(v) ≈ symmetrizer(T) * v` only validates that the
        # two derivations agree — it does not pin down the convention. The
        # three checks below pin physical correctness directly, so a
        # regression that conjugates basis_embedding (and T(v) in tandem)
        # would be caught here even though it passes the consistency test.
        L_orth = 6
        for k in 0:L_orth÷2
            Bk = TranslationalBasis(L = L_orth, k = k, base = 2, threaded = false)
            iszero(size(Bk, 1)) && continue
            S = symmetrizer(DoubleBasis(Bk, Bk))
            @test S ≈ I atol = 1e-10  # orthonormality within a sector
        end
        for k1 in 0:L_orth-1, k2 in (k1+1):L_orth-1
            B1 = TranslationalBasis(L = L_orth, k = k1, base = 2, threaded = false)
            B2 = TranslationalBasis(L = L_orth, k = k2, base = 2, threaded = false)
            (iszero(size(B1, 1)) || iszero(size(B2, 1))) && continue
            S = symmetrizer(DoubleBasis(B1, B2))
            @test norm(S) < 1e-10  # distinct momentum sectors are orthogonal
        end
        # Projection identity: a momentum eigenstate built in Bfull projects
        # exactly to the corresponding unit vector in Bk-coordinates.
        Bfull_orth = TensorBasis(L = L_orth, base = 2)
        for k in 0:L_orth-1
            Bk = TranslationalBasis(L = L_orth, k = k, base = 2, threaded = false)
            iszero(size(Bk, 1)) && continue
            for j in 1:min(3, size(Bk, 1))
                v = zeros(ComplexF64, 2^L_orth)
                rep = Bk.I[j] - 1
                mask = (1 << L_orth) - 1
                cur, n = rep, 1
                while true
                    v[cur + 1] += Bk.C[n]
                    cur = ((cur >> 1) | (cur << (L_orth - 1))) & mask
                    cur == rep && break
                    n += 1
                end
                v ./= norm(v)
                c = DoubleBasis(Bk, Bfull_orth)(v)
                expected = zeros(ComplexF64, size(Bk, 1))
                expected[j] = 1
                @test c ≈ expected atol = 1e-10
            end
        end
    end

    σz = Array(spin("Z"))
    dm = densitymatrix([1.0, 0.0])
    @test expectation(σz, dm) ≈ 1.0

    H = zeros(2, 2)
    jumps = [sqrt(0.2) * [0.0 1.0; 0.0 0.0]]
    lb = lindblad(H, jumps)
    dm2 = lb(dm, 0.1, order = 4)
    @test tr(dm2.ρ) ≈ 1.0 atol = 1e-8
    @test all(isreal, eigvals(Hermitian(dm2.ρ)))

    ql = quadraticlindblad(zeros(4, 4), zeros(4, 2), [zeros(4, 4)])
    cm = covariancematrix([1, 0])
    cm2 = ql(cm, 0.1, order = 3)
    @test size(cm2.Γ) == (4, 4)

    A = [1.0 0.0; 0.0 -1.0]
    B = zeros(2, 2)
    M = majoranaform(A, B)
    @test size(M) == (4, 4)

    ops = [spin("X"), spin("Z")]
    vec = [1.0, 0.0]
    cmat = covmat(ops, vec)
    @test size(cmat) == (2, 2)
    sol = qimsolve(ops, vec)
    @test size(sol, 1) == 2

    @testset "qimsolve returns all null directions when all variances are small" begin
        null_ops = [zeros(2, 2), zeros(2, 2)]
        null_sol = qimsolve(null_ops, vec; tol = 1e-7)
        @test size(null_sol) == (2, 2)
    end

    @testset "simplify handles columns that eliminate to zero" begin
        # Two linearly dependent columns: elimination zeroes the second one.
        h = Float64[1.0 1.0;
                    0.0 0.0]
        result = EDKit.simplify(copy(h))
        @test result[:, 1] ≈ [1.0, 0.0]
        @test all(iszero, result[:, 2])

        # qimsolve with linearly dependent ops should not crash.
        dep_ops = [Float64[1 0; 0 0], Float64[1 0; 0 0]]
        dep_sol = qimsolve(dep_ops, [1.0, 0.0])
        @test size(dep_sol, 1) == 2
    end
end

@testset "Orbit columns in product coordinates" begin
    for base in (2, 3), k in (0, 1)
        b = basis(L=6, base=base, N=3*(base-1), k=k, a=2)
        E = sector_embedding(b)
        full = TensorBasis(L=6, base=base)
        selected = ProjectedBasis(L=6, base=base, f=d -> iszero(first(d)))
        x = random_state(b)
        for (target, ref) in ((full, E), (selected, E[selected.I, :]))
            overlap = DoubleBasis(target, b)
            S = symmetrizer(overlap)
            @test Matrix(S) ≈ ref
            @test overlap(x) ≈ ref*x
            @test all(col -> issorted(view(rowvals(S), nzrange(S, col))), axes(S, 2))
        end
    end
    dilute = ProjectedBasis(L=22, N=1, threaded=false)
    E = EDKit.basis_embedding(dilute)
    @test size(E) == (2^22, 22)
    @test rowvals(E) == dilute.I
    @test all(isone, nonzeros(E))
    @test (@allocated EDKit.basis_embedding(dilute)) < 128_000
end
