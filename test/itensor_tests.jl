@testset "ITensor Integration" begin
    @testset "MPS/Vector Conversion" begin
        for L in 2:4, d in 2:3
            v = randn(ComplexF64, d^L) |> normalize
            s = siteinds(d, L)
            ψ = vec2mps(v, s)
            @test mps2vec(ψ) ≈ v
        end
    end

    @testset "Product MPS And Operator Conversion" begin
        @test :ent_specs in names(EDKit; all = false)

        s = siteinds(2, 4)
        states = [[1.0, 0.0], [0.0, 1.0], [1 / sqrt(2), 1 / sqrt(2)], [1.0, 0.0]]
        ψp = EDKit.productstate(s, states)
        @test norm(mps2vec(ψp) - kron(states...)) < 1e-12
        @test mps2vec(EDKit.productstate(s[1:1], [[0.6, 0.8]])) ≈ [0.6, 0.8]

        mat = randn(ComplexF64, 4, 4)
        op = mat2op(mat, s[1], s[2])
        @test op2mat(op, s[1], s[2]) ≈ mat
        @test op2mat(mat2op(sparse(mat), s[1], s[2]), s[1], s[2]) ≈ mat
    end

    @testset "Symmetry-Resolved mps2vec" begin
        L = 6
        B = basis(L = L, N = L ÷ 2, k = 0, p = 1)
        P = sector_embedding(B)
        v_sector = randn(ComplexF64, size(B, 1)) |> normalize
        ψ_full = P * v_sector
        ψ_mps = vec2mps(ψ_full, siteinds(B.B, length(B)))
        @test mps2vec(ψ_mps, B) ≈ v_sector atol = 1e-10

        B2 = basis(L = L, N = L ÷ 2, k = 0, p = 1, a = 2)
        P2 = sector_embedding(B2)
        v2 = randn(ComplexF64, size(B2, 1)) |> normalize
        ψ2 = vec2mps(P2 * v2, siteinds(B2.B, length(B2)))
        @test mps2vec(ψ2, B2) ≈ v2 atol = 1e-10

        mixed = EDKit.productstate(siteinds(2, 2), [[0.0, 1.0], [0.0, 1.0]])
        mixed[2] = im * mixed[2]
        @test mps2vec(mixed, basis(L=2, N=0)) ≈ [im]
    end

    @testset "Pauli Basis Utilities" begin
        for L in 1:3
            coeffs = randn(4^L)
            @test pauli_list(pauli(coeffs)) ≈ coeffs
        end

        nonhermitian = ComplexF64[1 1 + 2im; 0 3im]
        complex_coeffs = pauli_list(nonhermitian, ComplexF64)
        @test pauli(complex_coeffs) ≈ nonhermitian

        H = randn(ComplexF64, 4, 4) |> Hermitian |> Array
        ρ = randn(ComplexF64, 4, 4)
        ρ = ρ * ρ'
        ρ ./= tr(ρ)
        @test pauli(commutation_mat(H) * pauli_list(ρ)) ≈ -1im * (H * ρ - ρ * H)

        Lm = randn(ComplexF64, 4, 4)
        @test pauli(dissipation_mat(Lm) * pauli_list(ρ)) ≈ Lm * ρ * Lm' - (Lm' * Lm * ρ + ρ * Lm' * Lm) / 2
    end

    @testset "PMPS And MPO Conversion" begin
        s = siteinds("S=1/2", 3)
        ps = siteinds("Pauli", 3)
        ψ = vec2mps(randn(ComplexF64, 2^3) |> normalize, s)
        pmps = mps2pmps(ψ, ps)
        mpo = pmps2mpo(pmps, s)
        pmpo = mpo2pmpo(mpo, ps)
        @test length(pmps) == 3
        @test length(mpo) == 3
        @test length(pmpo) == 3

        ψ1 = vec2mps(ComplexF64[1, im] / sqrt(2), s[1:1])
        @test mps2vec(mps2pmps(ψ1, ps[1:1])) ≈ [0.5, 0, 0.5, 0]
    end

    @testset "Pauli MPO sandwich map" begin
        s = siteinds("S=1/2", 2)
        ps = siteinds("Pauli", 2)
        identity = MPO(s, "Id")
        phased = copy(identity)
        phased[1] = (1 + im) * phased[1]
        phased[2] = phased[2] / (1 + im)
        @test op2mat(prod(mpo2pmpo(phased, ps)), ps...) ≈ Matrix{Float64}(I, 16, 16)

        raising = ComplexF64[0 1; 0 0]
        for L in 1:2
            ss, pp = s[1:L], ps[1:L]
            h = L == 1 ? raising : kron(raising, Matrix{Float64}(I, 2, 2))
            H = MPO(mat2op(h, ss...), ss)
            actual = op2mat(prod(mpo2pmpo(H, pp)), pp...)
            @test actual[:, 1] ≈ pauli_list(h * h')
        end

        h = random_matrix(4, 4; rng=stable_rng(112))
        H = MPO(mat2op(h, s...), s)
        l = linkind(H, 1)
        lnew = sim(l)
        gauge = Matrix{ComplexF64}(I, dim(l), dim(l))
        gauge[1, 2] = 0.2 + 0.7im
        gauge[2, 2] = 1.5 - 0.3im
        H[1] *= ITensor(gauge, l, lnew)
        H[2] *= ITensor(inv(gauge), lnew, l)
        @test op2mat(prod(H), s...) ≈ h
        expected = EDKit.pauli_op_mat(ρ -> h * ρ * h', 2)
        @test op2mat(prod(mpo2pmpo(H, ps)), ps...) ≈ expected atol = 1e-10
    end

    @testset "Pauli-MPS Expectations" begin
        Z = pauli(4)
        @testset "One-site identity environment" begin
            pmps = vec2mps([0.5, 0.0, 0.0, 0.5], siteinds("Pauli", 1))
            @test EDKit.density_expect(pmps, 4) ≈ [1.0]
            @test EDKit.density_expect(pmps, Z) ≈ [1.0]
        end

        ψ = vec2mps([0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0], siteinds(2, 3))
        pmps = mps2pmps(ψ, siteinds("Pauli", 3))  # |010⟩
        expected = [1.0, -1.0, 1.0]
        @test EDKit.density_expect(pmps, 4) ≈ expected
        @test EDKit.density_expect(pmps, Z) ≈ expected
        @test EDKit.density_expect(pmps, pauli(1)) ≈ ones(3)
        @test EDKit.density_expect(pmps, kron(Z, pauli(1))) ≈ expected[1:2]
        @test EDKit.density_expect(pmps, 4; normalize=false) ≈ expected / 8
        @test EDKit.density_expect(pmps, Z; normalize=false) ≈ expected / 8
    end

    @testset "MPS Entanglement Spectrum" begin
        bell = [1.0, 0.0, 0.0, 1.0] / sqrt(2)
        ψ = vec2mps(bell, siteinds(2, 2))
        singular_values = ent_spec(bell, [1], TensorBasis(L=2))
        @test singular_values ≈ fill(1 / sqrt(2), 2)
        @test ent_specs(ψ, 1) ≈ singular_values .^ 2
        @test ent_specs!(ψ, 1) ≈ singular_values .^ 2
        @test ent_S(ψ, 1) ≈ log(2)
    end

    @testset "TEBD Smoke Tests" begin
        s = siteinds("S=1/2", 4)
        h2 = [Array(spin((0.1, "xx"), (0.2, "zz"))) for _ in 1:3]
        gates = tebd4(h2, s, 0.05)
        @test !isempty(gates)

        ψ = vec2mps(randn(ComplexF64, 2^4) |> normalize, s)
        idgates = [mat2op(Matrix(I, 4, 4), s[i], s[i+1]) for i in 1:3]
        before = mps2vec(ψ)
        tebd_n!(ψ, idgates, reverse(idgates), cutoff = 1e-12, maxdim = 16)
        @test norm(mps2vec(ψ)) ≈ 1.0 atol = 1e-10
        @test abs(abs(dot(before, mps2vec(ψ))) - 1) < 1e-8
    end

    @testset "Full-chain TEBD sweep" begin
        s = siteinds(2, 2)
        v = ComplexF64[1, 0, 0, 0]
        A = exp(-0.23im * Matrix(kron(pauli(2), pauli(2))))
        B = exp(0.34im * Matrix(kron(pauli(4), pauli(2))))
        ψ = vec2mps(v, s)
        @test tebd_n!(ψ, [mat2op(A, s...)], [mat2op(B, s...)]; cutoff=0, maxdim=4) === ψ
        @test mps2vec(ψ) ≈ B * A * v

        ψ = vec2mps(v, s)
        tebd_n!(ψ, [mat2op(A, s...)], [mat2op(B, s...)]; cutoff=0, maxdim=1)
        @test dim(linkind(ψ, 1)) == 1
        @test norm(mps2vec(ψ)) ≈ 1

        ψ1 = vec2mps(ComplexF64[1, 0], s[1:1])
        tebd_n!(ψ1, [mat2op(pauli(2), s[1])], [mat2op(pauli(4), s[1])])
        @test mps2vec(ψ1) ≈ [0, -1]
    end
end

#----------------------------------------------------------------------------------------------------
# Pauli MPS / MPO round-trips (adopted from TensorTest.jl, ext-1)
#----------------------------------------------------------------------------------------------------
@testset "Pauli PMPS fidelity round-trip" begin
    for L in 2:7
        s = siteinds("S=1/2", L)
        ps = siteinds("Pauli", L)
        vec = rand(ComplexF64, 2^L) |> normalize!
        ρ = vec * vec'
        pmps = vec2mps(pauli_list(ρ), ps)
        mpo = pmps2mpo(pmps, s)
        ψ = vec2mps(vec, s)
        @test inner(ψ', mpo, ψ) ≈ 1.0
    end
end

@testset "MPS -> PMPS round-trip" begin
    for L in 2:7
        s = siteinds("S=1/2", L)
        ps = siteinds("Pauli", L)
        vec = rand(ComplexF64, 2^L) |> normalize!
        ψ = vec2mps(vec, s)
        pmps = mps2pmps(ψ, ps)
        mpo = pmps2mpo(pmps, s)
        @test inner(ψ', mpo, ψ) ≈ 1.0
    end
end
