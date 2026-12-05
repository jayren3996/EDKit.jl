using EDKit
using LinearAlgebra
using Random
using Test

# Access internal functions for testing
import EDKit: compile_benes, apply_benes, apply_perm_int, BenesNetwork,
              AbelianOperator, check_min, shift_canonical!, check_min_int,
              shift_canonical_int, _gosper_next, _gosper_enumerate, _has_all_benes,
              apply_perm!, apply_inv!, init!, phase, order

@testset "Abelian Overhaul" begin

    @testset "Benes Network" begin
        @testset "Identity permutation" begin
            for L in [4, 8, 12, 16]
                perm = collect(1:L)
                bn = compile_benes(perm, L)
                for s in UInt64(0):UInt64(min(2^L - 1, 255))
                    @test apply_benes(bn, s, L) == s
                end
            end
        end

        @testset "Reverse permutation" begin
            for L in [4, 6, 8]
                perm = collect(L:-1:1)
                bn = compile_benes(perm, L)
                for s in UInt64(0):UInt64(2^L - 1)
                    expected = apply_perm_int(s, perm, L)
                    @test apply_benes(bn, s, L) == expected
                end
            end
        end

        @testset "Disjoint swaps with equal spacing share a layer" begin
            L = 8
            perm = [2, 1, 4, 3, 6, 5, 8, 7]
            bn = compile_benes(perm, L)
            @test length(bn.layers) == 1
            for s in UInt64(0):UInt64(2^L - 1)
                @test apply_benes(bn, s, L) == apply_perm_int(s, perm, L)
            end
        end

        @testset "Cyclic shift" begin
            for L in [4, 6, 8]
                # Shift by 1: site i -> site mod1(i-1, L)
                perm = Vector{Int}(undef, L)
                for i in 1:L
                    perm[i] = mod1(i - 1, L)
                end
                bn = compile_benes(perm, L)
                for s in UInt64(0):UInt64(2^L - 1)
                    expected = apply_perm_int(s, perm, L)
                    @test apply_benes(bn, s, L) == expected
                end
            end
        end

        @testset "Random permutations L=$L" for L in [4, 8, 12, 16]
            rng = MersenneTwister(42 + L)
            for _ in 1:5
                perm = randperm(rng, L)
                bn = compile_benes(perm, L)
                # Test a subset of states
                ntest = min(2^L, 256)
                states = L <= 8 ? collect(UInt64(0):UInt64(2^L - 1)) :
                         UInt64.(rand(rng, 0:2^L-1, ntest))
                for s in states
                    expected = apply_perm_int(s, perm, L)
                    result = apply_benes(bn, s, L)
                    @test result == expected
                end
            end
        end
    end

    @testset "AbelianOperator Constructor" begin
        @testset "Translation generator" begin
            L = 6
            perm = Vector{Int}(undef, L)
            for i in 1:L
                perm[i] = mod1(i - 1, L)
            end
            ag = AbelianOperator(L, 0, perm)
            @test order(ag) == L
            @test length(ag.perm) == 1
            @test ag.perm[1] == perm
            @test !any(ag.inv[1])
        end

        @testset "Parity generator" begin
            L = 6
            perm = collect(L:-1:1)
            ag = AbelianOperator(2, 1, perm)
            @test order(ag) == 2
        end

        @testset "Spin-flip generator" begin
            L = 6
            perm = collect(1:L)
            inv_mask = trues(L)
            ag = AbelianOperator(2, 0, perm; inv=inv_mask)
            @test order(ag) == 2
            @test all(ag.inv[1])
        end

        @testset "Mixed permutation-inversion period" begin
            perm = [2, 1]
            inv_mask = BitVector([true, false])
            ag = AbelianOperator(4, 0, perm; inv=inv_mask)
            dgt = [0, 1]
            original = copy(dgt)
            for _ in 1:4
                ag(dgt, 2)
            end
            @test dgt == original
        end

        @testset "Combination (direct product)" begin
            L = 6
            perm_t = Vector{Int}(undef, L)
            for i in 1:L; perm_t[i] = mod1(i - 1, L); end
            perm_p = collect(L:-1:1)
            ag1 = AbelianOperator(L, 0, perm_t)
            ag2 = AbelianOperator(2, 0, perm_p)
            ag = ag1 + ag2
            @test order(ag) == 2L
            @test length(ag.perm) == 2
        end

        @testset "Apply permutation to digit buffer" begin
            L = 4
            perm = [2, 3, 4, 1]  # perm[i]=j: value at site i goes to site j
            dgt = [1, 0, 0, 1]
            apply_perm!(dgt, perm)
            # dgt_new[2]=dgt_old[1]=1, dgt_new[3]=dgt_old[2]=0,
            # dgt_new[4]=dgt_old[3]=0, dgt_new[1]=dgt_old[4]=1
            @test dgt == [1, 1, 0, 0]
        end

        @testset "Odometer advances correctly" begin
            L = 4
            perm_t = Vector{Int}(undef, L)
            for i in 1:L; perm_t[i] = mod1(i - 1, L); end
            ag = AbelianOperator(L, 1, perm_t)
            init!(ag)
            dgt = [1, 0, 1, 0]
            original = copy(dgt)
            # Apply L times should return to original
            for _ in 1:L
                ag(dgt, 2)
            end
            @test dgt == original
        end

        @testset "Reject invalid generator definitions" begin
            @test_throws Exception AbelianOperator(4, 0, [1, 2, 2, 4])
            @test_throws Exception AbelianOperator(3, 0, [2, 3, 4, 1])
            @test_throws Exception AbelianOperator(4, 0, [2, 3, 4, 1]; inv=trues(3))
        end
    end

    @testset "Integer Orbit Search" begin
        @testset "check_min_int matches check_min" begin
            L = 6
            perm_t = Vector{Int}(undef, L)
            for i in 1:L; perm_t[i] = mod1(i - 1, L); end
            ag = AbelianOperator(L, 0, perm_t)

            dgt = zeros(Int, L)
            for idx in 1:2^L
                change!(dgt, idx; base=Int64(2))
                ag_copy1 = deepcopy(ag)
                ag_copy2 = deepcopy(ag)
                q1, n1 = check_min(dgt, ag_copy1; base=2)
                q2, n2 = check_min_int(UInt64(idx - 1), ag_copy2, L)
                @test q1 == q2
                @test n1 == n2
            end
        end

        @testset "check_min scratch overload matches allocating path" begin
            L = 6
            perm_t = Vector{Int}(undef, L)
            for i in 1:L; perm_t[i] = mod1(i - 1, L); end
            ag = AbelianOperator(L, 0, perm_t)
            dgt = zeros(Int, L)
            tmp = similar(dgt)
            for idx in 1:2^L
                change!(dgt, idx; base=Int64(2))
                dgt_copy1 = copy(dgt)
                dgt_copy2 = copy(dgt)
                ag_copy1 = deepcopy(ag)
                ag_copy2 = deepcopy(ag)
                q1, n1 = check_min(dgt_copy1, ag_copy1; base=2)
                q2, n2 = check_min(dgt_copy2, ag_copy2, tmp; base=2)
                @test q1 == q2
                @test n1 == n2
            end
        end

        @testset "shift_canonical_int matches shift_canonical!" begin
            L = 6
            perm_t = Vector{Int}(undef, L)
            for i in 1:L; perm_t[i] = mod1(i - 1, L); end
            ag = AbelianOperator(L, 1, perm_t)

            dgt = zeros(Int, L)
            for idx in 1:2^L
                change!(dgt, idx; base=Int64(2))
                dgt_copy = copy(dgt)
                ag_copy1 = deepcopy(ag)
                ag_copy2 = deepcopy(ag)
                Im1, g1 = shift_canonical!(dgt_copy, ag_copy1; base=2)
                Im2, g2 = shift_canonical_int(UInt64(idx - 1), ag_copy2, L)
                @test Im1 == Im2
            end
        end

        @testset "Combined symmetry integer path" begin
            L = 6
            perm_t = Vector{Int}(undef, L)
            for i in 1:L; perm_t[i] = mod1(i - 1, L); end
            perm_p = collect(L:-1:1)
            ag = AbelianOperator(L, 0, perm_t) + AbelianOperator(2, 0, perm_p)

            dgt = zeros(Int, L)
            for idx in 1:2^L
                change!(dgt, idx; base=Int64(2))
                ag1 = deepcopy(ag)
                ag2 = deepcopy(ag)
                q1, n1 = check_min(dgt, ag1; base=2)
                q2, n2 = check_min_int(UInt64(idx - 1), ag2, L)
                @test q1 == q2
                @test n1 == n2
            end
        end
    end

    @testset "Gosper's Hack" begin
        @testset "_gosper_next" begin
            # Starting from 0b0111 (7), next with 3 bits in 4 positions
            s = UInt64(0b0111)
            s = _gosper_next(s)
            @test s == UInt64(0b1011)
            s = _gosper_next(s)
            @test s == UInt64(0b1101)
            s = _gosper_next(s)
            @test s == UInt64(0b1110)
        end

        @testset "_gosper_enumerate" begin
            # L=4, N=2: should give C(4,2) = 6 states
            result = _gosper_enumerate(4, 2)
            @test length(result) == 6
            # Check they all have exactly 2 bits set
            for idx in result
                @test count_ones(idx - 1) == 2
            end
            # Sorted
            @test issorted(result)

            # Edge cases
            @test _gosper_enumerate(4, 0) == [1]
            @test _gosper_enumerate(4, 4) == [16]

            # L=8, N=4: C(8,4) = 70
            result8 = _gosper_enumerate(8, 4)
            @test length(result8) == 70

            @test_throws Exception _gosper_enumerate(64, 1)
            @test_throws Exception basis(; L=64, N=63, k=0, threaded=false)
            @test_throws Exception compile_benes(collect(1:65), 65)
        end

        @testset "Fixed-N path respects extra predicate" begin
            B_empty = basis(; L=4, N=2, k=0, f=_ -> false, threaded=false)
            @test size(B_empty, 1) == 0
        end
    end

    @testset "AbelianBasis Construction and Eigenvalues" begin
        L = 8
        XXZ = spin((1.0, "xx"), (1.0, "yy"), (0.4, "zz"))
        full_vals = eigvals(Hermitian(trans_inv_operator(XXZ, 2, L))) |> sort

        @testset "k-sectors reconstruct full spectrum" begin
            vals_k = Float64[]
            for k in 0:L-1
                B = basis(L=L, k=k)
                append!(vals_k, eigvals(Hermitian(trans_inv_operator(XXZ, 2, B))))
            end
            @test sort(vals_k) ≈ full_vals
        end

        @testset "k+p sectors reconstruct k=0 spectrum" begin
            Bk0 = basis(L=L, k=0)
            vals_k0 = eigvals(Hermitian(trans_inv_operator(XXZ, 2, Bk0))) |> sort

            vals_kp = Float64[]
            for p in (1, -1)
                B = basis(L=L, k=0, p=p)
                append!(vals_kp, eigvals(Hermitian(trans_inv_operator(XXZ, 2, B))))
            end
            @test sort(vals_kp) ≈ vals_k0
        end

        @testset "N+k sectors reconstruct N sector" begin
            Nhalf = L ÷ 2
            BN = basis(L=L, N=Nhalf)
            vals_N = eigvals(Hermitian(trans_inv_operator(XXZ, 2, BN))) |> sort

            vals_Nk = Float64[]
            for k in 0:L-1
                B = basis(L=L, N=Nhalf, k=k)
                sz = size(B, 1)
                sz == 0 && continue
                append!(vals_Nk, eigvals(Hermitian(trans_inv_operator(XXZ, 2, B))))
            end
            @test sort(vals_Nk) ≈ vals_N
        end

        @testset "N+k+z sectors at half-filling" begin
            Nhalf = L ÷ 2
            BNk = basis(L=L, N=Nhalf, k=1)
            vals_Nk = eigvals(Hermitian(trans_inv_operator(XXZ, 2, BNk))) |> sort

            vals_Nkz = Float64[]
            for z in (1, -1)
                B = basis(L=L, N=Nhalf, k=1, z=z)
                sz = size(B, 1)
                sz == 0 && continue
                append!(vals_Nkz, eigvals(Hermitian(trans_inv_operator(XXZ, 2, B))))
            end
            @test sort(vals_Nkz) ≈ vals_Nk
        end
    end

    @testset "Full Symmetric Basis (N+k+p+z)" begin
        L = 8
        Nhalf = L ÷ 2
        XXZ = spin((1.0, "xx"), (1.0, "yy"), (0.4, "zz"))

        # k=0 sector with N, p, z
        BNk0 = basis(L=L, N=Nhalf, k=0)
        vals_Nk0 = eigvals(Hermitian(trans_inv_operator(XXZ, 2, BNk0))) |> sort

        vals_full_sym = Float64[]
        for p in (1, -1), z in (1, -1)
            B = basis(L=L, N=Nhalf, k=0, p=p, z=z)
            sz = size(B, 1)
            sz == 0 && continue
            append!(vals_full_sym, eigvals(Hermitian(trans_inv_operator(XXZ, 2, B))))
        end
        @test sort(vals_full_sym) ≈ vals_Nk0
    end

    @testset "Symmetries keyword" begin
        L = 6
        # Translation as a custom symmetry should give same result as k keyword
        perm_t = Vector{Int}(undef, L)
        for i in 1:L; perm_t[i] = mod1(i - 1, L); end

        B1 = basis(L=L, k=0)
        B2 = basis(L=L, symmetries=[(perm_t, 0)])
        @test size(B1) == size(B2)
        @test B1.I == B2.I

        @testset "Reject invalid custom symmetry inputs" begin
            @test_throws Exception basis(; L=4, symmetries=[([1, 2, 2, 4], 0)])
            @test_throws Exception basis(; L=4, symmetries=[([1, 2, 3], 0)])
            @test_throws Exception basis(; L=4, symmetries=[([1, 2, 3, 4, 5], 0)])
            @test_throws Exception basis(; L=4, symmetries=[([2, 3, 4, 1], 0, trues(3))])
            @test_throws Exception basis(; L=4, symmetries=[([2, 3, 4, 1], 0, falses(4), :bad)])

            T = [4, 1, 2, 3]
            P = [4, 3, 2, 1]
            @test_throws Exception basis(; L=4, symmetries=[(T, 0), (P, 0)])
            @test size(basis(; L=4, symmetries=[(T, 0), (P, 0)], allow_noncommuting_symmetries=true), 1) > 0
        end
    end

    @testset "2D Lattice Symmetries" begin
        # 3x3 square lattice with Heisenberg model
        Lx, Ly = 3, 3
        L = Lx * Ly
        sites = [(x, y) for y in 0:Ly-1 for x in 0:Lx-1]

        T_x = [mod(x + 1, Lx) + Lx * y + 1 for (x, y) in sites]
        T_y = [x + Lx * mod(y + 1, Ly) + 1 for (x, y) in sites]

        # Build 2D Heisenberg Hamiltonian
        XXZ = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
        bonds = Tuple{Int,Int}[]
        for (x, y) in sites
            i = x + Lx * y + 1
            push!(bonds, (i, mod(x + 1, Lx) + Lx * y + 1))
            push!(bonds, (i, x + Lx * mod(y + 1, Ly) + 1))
        end

        # Full-space eigenvalues
        H_full = operator([XXZ for _ in bonds], [[b[1], b[2]] for b in bonds], L)
        full_vals = eigvals(Hermitian(Array(H_full))) |> sort

        # Verify: all (kx, ky) sectors reconstruct full spectrum
        vals_all_k = Float64[]
        for kx in 0:Lx-1, ky in 0:Ly-1
            B = basis(; L, base=2, symmetries=[(T_x, kx), (T_y, ky)])
            iszero(size(B, 1)) && continue
            H = operator([XXZ for _ in bonds], [[b[1], b[2]] for b in bonds], B)
            append!(vals_all_k, eigvals(Hermitian(Array(H))))
        end
        @test sort(vals_all_k) ≈ full_vals

        # Test with particle conservation
        N = L ÷ 2
        H_N_ref = operator([XXZ for _ in bonds], [[b[1], b[2]] for b in bonds],
                            basis(; L, N))
        ref_vals = eigvals(Hermitian(Array(H_N_ref))) |> sort
        vals_k_N = Float64[]
        for kx in 0:Lx-1, ky in 0:Ly-1
            B = basis(; L, N, base=2, symmetries=[(T_x, kx), (T_y, ky)])
            iszero(size(B, 1)) && continue
            H = operator([XXZ for _ in bonds], [[b[1], b[2]] for b in bonds], B)
            append!(vals_k_N, eigvals(Hermitian(Array(H))))
        end
        @test sort(vals_k_N) ≈ ref_vals

        # Also test a smaller 2x3 lattice for speed
        Lx2, Ly2 = 2, 3
        L2 = Lx2 * Ly2
        sites2 = [(x, y) for y in 0:Ly2-1 for x in 0:Lx2-1]
        T_x2 = [mod(x + 1, Lx2) + Lx2 * y + 1 for (x, y) in sites2]
        T_y2 = [x + Lx2 * mod(y + 1, Ly2) + 1 for (x, y) in sites2]

        bonds2 = Tuple{Int,Int}[]
        for (x, y) in sites2
            i = x + Lx2 * y + 1
            push!(bonds2, (i, mod(x + 1, Lx2) + Lx2 * y + 1))
            push!(bonds2, (i, x + Lx2 * mod(y + 1, Ly2) + 1))
        end
        unique_bonds2 = Set(minmax(i, j) for (i, j) in bonds2)
        @test length(bonds2) == 12
        @test length(unique_bonds2) == 9

        H2_full = operator([XXZ for _ in bonds2], [[b[1], b[2]] for b in bonds2], L2)
        full_vals2 = eigvals(Hermitian(Array(H2_full))) |> sort

        vals2 = Float64[]
        for kx in 0:Lx2-1, ky in 0:Ly2-1
            B = basis(; L=L2, base=2, symmetries=[(T_x2, kx), (T_y2, ky)])
            iszero(size(B, 1)) && continue
            H = operator([XXZ for _ in bonds2], [[b[1], b[2]] for b in bonds2], B)
            append!(vals2, eigvals(Hermitian(Array(H))))
        end
        @test sort(vals2) ≈ full_vals2

        @testset "2D momentum phase convention" begin
            Bkx = basis(; L=L2, base=2, symmetries=[(T_x2, 1), (T_y2, 0)])
            embed = symmetrizer(DoubleBasis(TensorBasis(; L=L2, base=2), Bkx))
            phase_x = exp(2π * im / Lx2)

            permuted = similar(embed)
            dgt = zeros(Int, L2)
            tmp = similar(dgt)
            fill!(permuted, 0)
            for j in 1:size(embed, 1)
                change!(dgt, j; base=2)
                apply_perm!(dgt, T_x2, tmp)
                jp = index(dgt; base=2)
                permuted[jp, :] .= embed[j, :]
            end
            @test permuted ≈ phase_x .* embed
        end
    end

    @testset "Threaded custom symmetries match serial construction" begin
        Threads.nthreads() > 1 || begin
            @info "Skipping threaded custom-symmetry regression; nthreads=$(Threads.nthreads())"
            return
        end

        Lx, Ly = 4, 4
        L = Lx * Ly
        linear(x, y) = (y - 1) * Lx + x

        Tx2 = [linear(mod1(x + 2, Lx), y) for y in 1:Ly for x in 1:Lx]
        Ty2 = [linear(x, mod1(y + 2, Ly)) for y in 1:Ly for x in 1:Lx]

        B_serial = basis(; L, N=L ÷ 2, base=2, symmetries=[(Tx2, 0), (Ty2, 0)], threaded=false)
        B_threaded = basis(; L, N=L ÷ 2, base=2, symmetries=[(Tx2, 0), (Ty2, 0)], threaded=true)

        @test size(B_threaded) == size(B_serial)
        @test B_threaded.I == B_serial.I
        @test B_threaded.R == B_serial.R
    end

    @testset "2D Entanglement" begin
        Lx, Ly = 3, 2
        L = Lx * Ly
        sites = [(x, y) for y in 0:Ly-1 for x in 0:Lx-1]

        T_x = [mod(x + 1, Lx) + Lx * y + 1 for (x, y) in sites]
        T_y = [x + Lx * mod(y + 1, Ly) + 1 for (x, y) in sites]

        XXZ = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
        bonds = Tuple{Int,Int}[]
        for (x, y) in sites
            i = x + Lx * y + 1
            push!(bonds, (i, mod(x + 1, Lx) + Lx * y + 1))
            push!(bonds, (i, x + Lx * mod(y + 1, Ly) + 1))
        end

        # Full space ground state
        H_full = operator([XXZ for _ in bonds], [[b[1], b[2]] for b in bonds], L)
        E_full, V_full = eigen(Hermitian(Array(H_full)))
        gs_full = V_full[:, 1]
        S_full = ent_S(gs_full, collect(1:L÷2), TensorBasis(; L, base=2))

        # Find the ground state across all momentum sectors
        best_E = Inf
        best_S = NaN
        for kx in 0:Lx-1, ky in 0:Ly-1
            B_sym = basis(; L, base=2, symmetries=[(T_x, kx), (T_y, ky)])
            iszero(size(B_sym, 1)) && continue
            H_sym = operator([XXZ for _ in bonds], [[b[1], b[2]] for b in bonds], B_sym)
            E_sym, V_sym = eigen(Hermitian(Array(H_sym)))
            if E_sym[1] < best_E
                best_E = E_sym[1]
                gs_sym = V_sym[:, 1]
                best_S = ent_S(gs_sym, collect(1:L÷2), B_sym)
            end
        end
        @test best_E ≈ E_full[1] atol=1e-10
        @test best_S ≈ S_full atol=1e-10
    end

    @testset "Performance Sanity Check" begin
        L = 16
        t = @elapsed begin
            B = basis(; L, N=L÷2, k=0)
        end
        @test size(B, 1) > 0
        @info "L=$L, N=$(L÷2), k=0 basis construction: $(round(t, digits=3))s, dim=$(size(B, 1))"

        XXZ = spin((1.0, "xx"), (1.0, "yy"), (0.5, "zz"))
        H = trans_inv_operator(XXZ, 2, B)
        v = randn(ComplexF64, size(B, 1))
        v ./= norm(v)
        t_mul = @elapsed (w = H * v)
        @test norm(w) > 0
        @info "Matrix-free multiply: $(round(t_mul, digits=4))s"

        # 2D performance
        Lx, Ly = 4, 3
        L2 = Lx * Ly
        sites = [(x, y) for y in 0:Ly-1 for x in 0:Lx-1]
        T_x = [mod(x + 1, Lx) + Lx * y + 1 for (x, y) in sites]
        T_y = [x + Lx * mod(y + 1, Ly) + 1 for (x, y) in sites]
        t2 = @elapsed begin
            B2 = basis(; L=L2, N=L2÷2, base=2, symmetries=[(T_x, 0), (T_y, 0)])
        end
        @test size(B2, 1) > 0
        @info "2D 4x3 basis (N=$(L2÷2), kx=0, ky=0): $(round(t2, digits=3))s, dim=$(size(B2, 1))"
    end

end

@testset "Momentum convention and compatible constraints" begin
    for (L, a, base) in ((7, 1, 2), (6, 2, 2), (6, 2, 3))
        k = 1
        N = L * (base - 1) - 1
        perm = [mod1(j + a, L) for j in 1:L]
        full = TensorBasis(; L, base)
        digits = zeros(Int, L)
        moved = [begin
            change!(full, i, digits)
            EDKit.index(circshift(digits, a); base)
        end for i in 1:size(full, 1)]
        for B in (basis(; L, N, k, a, base),
                  TranslationalBasis(; L, N, k, a, base),
                  basis(; L, N, base, symmetries=[(perm, k)]))
            E = sector_embedding(B)
            @test size(B, 1) == a
            @test E[invperm(moved), :] ≈ cispi(-2k / (L ÷ a)) * E
            @test E' * E ≈ I
        end
    end
    @test_throws ErrorException basis(L=4, k=1, p=-1)
    @test_throws ErrorException basis(L=6, a=2, k=1, p=1)
    @test_throws ErrorException basis(L=6, k=0, a=4)
    @test_throws ErrorException basis(L=4, z=0)
    @test size(basis(L=1, p=-1), 1) == 0
    @test size(basis(L=1, p=1), 1) == 2
    @test_throws ErrorException basis(L=4, N=2, symmetries=[(1:4, 0, [true, false, false, false])])
    for base in (2, 3)
        f = dgt -> dgt[1] == 0
        @test isempty(basis(; L=4, base, z=1, f).I)
        @test isempty(basis(; L=4, base, k=0, z=1, f).I)
        # Translation retains the all-zero orbit and any other complete orbit in f.
        @test basis(; L=4, base, k=0, f).I == [1]
        @test TranslationalBasis(; L=4, base, k=0, f).I == [1]
        @test TranslationParityBasis(; L=4, base, k=0, p=1, f).I == [1]
        @test isempty(TranslationFlipBasis(; L=4, base, k=0, p=1, f).I)
    end
end

@testset "Fixed-charge Abelian enumeration" begin
    for (dtype, L, base, N) in ((Int, 12, 3, 1), (Int128, 67, 2, 1))
        fast = basis(dtype; L, base, N, k=1)
        dedicated = TranslationalBasis(dtype; L, base, N, k=1)
        @test fast.I == dedicated.I
        @test fast.R ≈ dedicated.R
        @test size(fast, 1) == 1
    end
    # A low-level constructor uses N itself to constrain the state set.
    G = EDKit.AbelianOperator(4, 0, [2, 3, 4, 1])
    @test EDKit.AbelianBasis(L=4, base=3, N=2, G=G).I == basis(L=4, base=3, N=2, k=0).I

    L, base, N = 6, 3, 6
    Tx = [2, 1, 4, 3, 6, 5]
    Ty = [3, 4, 5, 6, 1, 2]
    symmetries = [(Tx, 1), (Ty, 2)]
    reference = basis(; L, base, N, symmetries)
    @test size(reference, 1) == 22
    for dtype in (UInt32, UInt64, UInt128)
        sector = basis(dtype; L, base, N, symmetries)
        @test sector.I == reference.I
        @test sector.R == reference.R
        @test basis(dtype; L, base, N).I == basis(; L, base, N).I
        @test isempty(basis(dtype; L, base, N=13, symmetries).I)
    end
end

@testset "Redundant lattice translations respect exact character relations" begin
    Lx, Ly = 2, 7
    L = Lx * Ly
    sites = [(x, y) for y in 0:Ly-1 for x in 0:Lx-1]
    translation(dx, dy) = [mod(x + dx, Lx) + Lx * mod(y + dy, Ly) + 1 for (x, y) in sites]
    Tx, Ty, Txy = translation(1, 0), translation(0, 1), translation(1, 1)
    # A one-unit charge defect can sit on any site, so the sector projector is
    # the outer product of the normalized lattice plane wave with itself.
    wave = [cispi(2 * (x / Lx + 2y / Ly)) / sqrt(L) for (x, y) in sites]
    for base in (2, 3)
        compatible = basis(; L, base, N=1, symmetries=[(Tx, 1), (Ty, 2), (Txy, 11)])
        incompatible = basis(; L, base, N=1, symmetries=[(Tx, 1), (Ty, 2), (Txy, 10)])
        @test size(compatible, 1) == 1
        @test size(incompatible, 1) == 0
        dgt = fill(base - 1, L)
        amplitudes = map(1:L) do site
            fill!(dgt, base - 1)
            dgt[site] -= 1
            coeff, _ = EDKit.index(compatible, dgt)
            conj(coeff) / order(compatible)
        end
        @test amplitudes * amplitudes' ≈ wave * wave'
    end
end
