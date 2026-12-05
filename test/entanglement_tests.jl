@testset "Entanglement Across Symmetry Sectors" begin
    @testset "Entropy handles Renyi-0 and unsorted zero weights" begin
        @test EDKit.entropy([0.5, 0.5]; α = 0) ≈ log(2)
        @test EDKit.entropy([0.0, 0.5, 0.5]) ≈ log(2)
        @test EDKit.entropy([0.0, 0.5, 0.5]; α = 0) ≈ log(2)
    end

    function generic_tensor_schmidt_reference(v::AbstractVector, Ainds::AbstractVector{<:Integer}, B::TensorBasis)
        dgt = similar(B.dgt)
        S = EDKit.schmidtmatrix(eltype(v), B, Ainds; dgt)
        for i in eachindex(v)
            EDKit.change!(B, i, dgt)
            EDKit.addto!(S, v[i])
        end
        S.M
    end

    @testset "TensorBasis Schmidt reshape path matches generic assembly" begin
        for L in 2:5, base in 2:3
            B = TensorBasis(L = L, base = base)
            v = randn(ComplexF64, size(B, 1)) + im * randn(ComplexF64, size(B, 1))
            cuts = Any[
                collect(1:max(1, L ÷ 2)),
                collect(max(1, L ÷ 2 + 1):L),
                collect(1:2:L),
                reverse(collect(1:max(1, L ÷ 2))),
            ]
            for Ainds in cuts
                @test EDKit.schmidt(v, Ainds, B) ≈ generic_tensor_schmidt_reference(v, Ainds, B)
            end
        end
    end

    function entropy_spectrum(B::AbstractBasis, mat::AbstractMatrix; cut = 1:length(B) ÷ 2)
        vals, vecs = eigen(Hermitian(trans_inv_operator(mat, 2, B)))
        sort([ent_S(vecs[:, i], collect(cut), B) for i in axes(vecs, 2)])
    end

    @testset "Momentum Resolves Tensor-Basis Entropies" begin
        L = 6
        mat = randn(ComplexF64, 4, 4) |> Hermitian |> Array

        B0 = TensorBasis(L = L, base = 2)
        S0 = entropy_spectrum(B0, mat)

        Ss = Float64[]
        for k in 0:L-1
            B = TranslationalBasis(L = L, k = k)
            append!(Ss, entropy_spectrum(B, mat))
        end
        @test sort(Ss) ≈ S0
    end

    @testset "Momentum Resolves Tensor-Basis Entropies With a=2" begin
        L = 6
        mat = randn(ComplexF64, 4, 4) |> Hermitian |> Array

        B0 = TensorBasis(L = L, base = 2)
        S0 = entropy_spectrum(B0, mat)

        Ss = Float64[]
        for k in 0:(L ÷ 2 - 1)
            B = TranslationalBasis(L = L, k = k, a = 2)
            append!(Ss, entropy_spectrum(B, mat))
        end
        @test sort(Ss) ≈ S0
    end

    @testset "Parity Splits k=0 And k=pi Sectors" begin
        L = 6
        h = 0.37
        mat = spin((1.0, "xx"), (0.8, "yy"), (0.4, "zz"))

        function solve(B)
            H = trans_inv_operator(mat, 2, B) + trans_inv_operator(spin((h, "z")), 1, B)
            eigen(Hermitian(H)).vectors
        end

        for k in (0, L ÷ 2)
            Bt = TranslationalBasis(L = L, k = k)
            Bp = TranslationParityBasis(L = L, k = k, p = 1)
            Bm = TranslationParityBasis(L = L, k = k, p = -1)
            vt, vp, vm = solve(Bt), solve(Bp), solve(Bm)
            for inds in (collect(1:L÷2), [1, 3], [2, 4, 6])
                St = sort([ent_S(vt[:, i], inds, Bt) for i in axes(vt, 2)])
                Sp = [ent_S(vp[:, i], inds, Bp) for i in axes(vp, 2)]
                Sm = [ent_S(vm[:, i], inds, Bm) for i in axes(vm, 2)]
                @test St ≈ sort(vcat(Sp, Sm))
            end
        end
    end

    @testset "Spin-Flip Splits Momentum Sectors" begin
        L = 6
        mat = spin((1.0, "xx"), (0.8, "yy"), (0.3, "zz"))

        for k in 0:L-1
            Bt = TranslationalBasis(L = L, k = k)
            Bp = TranslationFlipBasis(L = L, k = k, p = 1)
            Bm = TranslationFlipBasis(L = L, k = k, p = -1)
            vt = eigen(Hermitian(trans_inv_operator(mat, 2, Bt))).vectors
            vp = eigen(Hermitian(trans_inv_operator(mat, 2, Bp))).vectors
            vm = eigen(Hermitian(trans_inv_operator(mat, 2, Bm))).vectors
            for inds in (collect(1:L÷2), [1, 2], [2, 4, 6])
                St = sort([ent_S(vt[:, i], inds, Bt) for i in axes(vt, 2)])
                Sp = [ent_S(vp[:, i], inds, Bp) for i in axes(vp, 2)]
                Sm = [ent_S(vm[:, i], inds, Bm) for i in axes(vm, 2)]
                @test St ≈ sort(vcat(Sp, Sm))
            end
        end
    end

    @testset "Abelian basis matches dedicated symmetry constructors" begin
        L = 6
        N = L ÷ 2
        mat = spin((1.0, "xx"), (0.7, "yy"), (0.2, "zz"))

        cases = [
            (basis(L = L, N = N), ProjectedBasis(L = L, N = N)),
            (basis(L = L, k = 1), TranslationalBasis(L = L, k = 1)),
            (basis(L = L, p = 1), ParityBasis(L = L, p = 1)),
            (basis(L = L, z = 1), FlipBasis(L = L, p = 1)),
            (basis(L = L, N = N, k = 1), TranslationalBasis(L = L, N = N, k = 1)),
            (basis(L = L, N = N, p = 1), ParityBasis(L = L, N = N, p = 1)),
            (basis(L = L, N = N, z = 1), FlipBasis(L = L, N = N, p = 1)),
            (basis(L = L, k = 0, p = 1), TranslationParityBasis(L = L, k = 0, p = 1)),
            (basis(L = L, k = 1, z = 1), TranslationFlipBasis(L = L, k = 1, p = 1)),
            (basis(L = L, p = 1, z = 1), ParityFlipBasis(L = L, p = 1, z = 1)),
            (basis(L = L, N = N, k = 0, p = 1), basis(L = L, N = N, k = 0, p = 1)),
            (basis(L = L, N = N, k = 1, z = 1), basis(L = L, N = N, k = 1, z = 1)),
            (basis(L = L, N = N, p = 1, z = 1), basis(L = L, N = N, p = 1, z = 1)),
            (basis(L = L, k = 0, p = 1, z = 1), basis(L = L, k = 0, p = 1, z = 1)),
            (basis(L = L, N = N, k = 0, p = 1, z = 1), basis(L = L, N = N, k = 0, p = 1, z = 1)),
        ]

        for (Ba, Bb) in cases
            iszero(size(Ba, 1)) && continue
            va = eigen(Hermitian(trans_inv_operator(mat, 2, Ba))).vectors
            vb = eigen(Hermitian(trans_inv_operator(mat, 2, Bb))).vectors
            Sa = sort([ent_S(va[:, i], collect(1:L÷2), Ba) for i in axes(va, 2)])
            Sb = sort([ent_S(vb[:, i], collect(1:L÷2), Bb) for i in axes(vb, 2)])
            @test Sa ≈ Sb
        end
    end
end

@testset "Schmidt thread safety" begin
    L = 8
    B = TensorBasis(L = L, base = 2)
    Ainds = collect(1:L ÷ 2)

    rng = Random.MersenneTwister(42)
    nstates = 32
    states = [normalize!(randn(rng, ComplexF64, size(B, 1))) for _ in 1:nstates]

    # Use the generic onsite path (not the TensorBasis reshape fast path) so we
    # actually exercise schmidtmatrix/addto! — the code where the buffer race lived.
    sub = TensorBasis(L = length(Ainds), base = 2)
    other = TensorBasis(L = L - length(Ainds), base = 2)
    serial_spectra = [svdvals(EDKit.schmidt(v, Ainds, B; B1 = sub, B2 = other)) for v in states]

    threaded_spectra = Vector{Vector{Float64}}(undef, nstates)
    Threads.@threads for i in 1:nstates
        threaded_spectra[i] = svdvals(EDKit.schmidt(states[i], Ainds, B; B1 = sub, B2 = other))
    end

    for i in 1:nstates
        @test threaded_spectra[i] ≈ serial_spectra[i]
    end

    # AbelianBasis Schmidt also mutates the group iterator g; verify it is
    # equally safe under concurrent schmidt() calls. Use L=10 so the orbit
    # iteration is long enough that races manifest reliably.
    L_ab = 10
    Ba = basis(L = L_ab, N = L_ab ÷ 2, k = 1)
    Ainds_ab = collect(1:L_ab ÷ 2)
    H = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy"), (0.5, "zz")), 2, Ba)
    eigvecs = eigen(Hermitian(Array(H))).vectors
    nev = size(eigvecs, 2)
    serial_abel = [svdvals(EDKit.schmidt(eigvecs[:, i], Ainds_ab, Ba)) for i in 1:nev]
    threaded_abel = Vector{Vector{Float64}}(undef, nev)
    Threads.@threads for i in 1:nev
        threaded_abel[i] = svdvals(EDKit.schmidt(eigvecs[:, i], Ainds_ab, Ba))
    end
    for i in 1:nev
        @test threaded_abel[i] ≈ serial_abel[i]
    end
end

@testset "Physical Schmidt projection and trivial subsystem" begin
    full = TensorBasis(L=4)
    charged = ProjectedBasis(L=2, N=1)
    ghz = normalize(productstate([0, 0, 0, 0], full) + productstate([1, 1, 1, 1], full))
    @test iszero(EDKit.schmidt(ghz, 1:2, full; B1=charged, B2=charged))
    @test iszero(rdm(ghz, 1:2, full; B1=charged, B2=charged))

    L = 6
    rng = MersenneTwister(8)
    full = TensorBasis(; L)
    v = normalize(randn(rng, ComplexF64, size(full, 1)))
    A = [5, 3, 1]
    left = TranslationalBasis(L=3, k=1)
    right = basis(L=3, k=1)
    S = EDKit.schmidt(v, A, full)
    EA = sector_embedding(left)
    EB = sector_embedding(right)
    projected = EDKit.schmidt(v, A, full; B1=left, B2=right)
    @test projected ≈ EA' * S * conj(EB)
    @test tr(rdm(v, A, full; B1=left, B2=right)) ≈ norm(projected)^2

    mixed = MixedTensorBasis(dims=[2, 3])
    psi = normalize([1.0, 0, 0, 0, 1, 0])
    @test EDKit.schmidt(psi, 1:2, mixed) ≈ reshape(psi, 6, 1)
    @test EDKit.schmidt(psi, Int[], mixed) ≈ reshape(psi, 1, 6)
    @test ent_S(psi, 1:2, mixed) ≈ 0 atol=1e-14
    @test mutual_information(psi, [1], [2], mixed) ≈ 2log(2)
end

@testset "Fermionic momentum orbit amplitudes" begin
    L, N = 4, 2
    full = TensorBasis(; L)
    T = zeros(size(full)...)
    dgt = similar(full.dgt)
    for j in 1:size(full, 1)
        change!(full, j, dgt)
        sum(dgt) == N || continue
        sign = iszero(dgt[end]) ? 1 : -1
        T[index(circshift(dgt, 1)), j] = sign
    end
    rng = MersenneTwister(12)
    for k in 0:L-1
        B = TranslationalFermionBasis(; L, N, k)
        E = EDKit.basis_embedding(B)
        @test E ≈ sector_embedding(B)
        @test E' * E ≈ I
        @test T * E ≈ cis(-2π * k / L) * E
        v = normalize(randn(rng, ComplexF64, size(B, 1)))
        @test EDKit.schmidt(v, [2, 4], B) ≈ EDKit.schmidt(E * v, [2, 4], full)
    end
end

@testset "Orbit expansion follows the source sector" begin
    L = 32
    full_charge = ProjectedBasis(; L, N=L-1)
    source = TranslationalBasis(; L, N=L-1, k=1)
    overlap = DoubleBasis(full_charge, source)
    @test size(overlap) == (L, 1)
    @test abs.(overlap([1.0])) ≈ fill(inv(sqrt(L)), L)
    @test symmetrizer(overlap) * [1.0] ≈ overlap([1.0])

    for dtype in (Int32, Int128), base in (2, 3)
        B = TranslationalBasis(dtype; L=6, a=2, base, k=1)
        @test EDKit.basis_embedding(B) ≈ sector_embedding(B)
    end
end

@testset "Rényi entropy near one and at large orders" begin
    p = [0.75, 0.25]
    psi = [sqrt(p[1]), 0, 0, sqrt(p[2])]
    for α in (prevfloat(1.0), nextfloat(1.0), 1.0001, -2.0, 10_000.0, -Inf, Inf)
        expected = if isinf(α)
            -log(α > 0 ? maximum(p) : minimum(p))
        else
            Float64(log(sum(big(x)^BigFloat(α) for x in p)) / (1 - BigFloat(α)))
        end
        @test EDKit.entropy(p; α) ≈ expected
        @test ent_S(psi, [1], 2; α) ≈ expected
    end
end

@testset "Dilute onsite Schmidt spectra retain the full zero multiplicity" begin
    for b in (SpinlessFermionBasis(L=9, N=1), SpinfulFermionBasis(L=5, N=(0,1)),
              ProjectedBasis(L=6, base=3, N=1), ProjectedBasis(L=6, f=_ -> false))
        v = random_state(b)
        for cut in ([3, 1, 5], Int[], collect(1:length(b)))
            expected = svdvals(EDKit.schmidt(v, cut, b))
            @test EDKit.ent_spec(v, cut, b) ≈ expected
            @test ent_S(v, cut, b) ≈ EDKit.entropy(expected.^2) atol=1e-13
        end
    end
end

@testset "Fixed-charge Schmidt spectra" begin
    for (b, T) in ((SpinlessFermionBasis(L=10, N=5), Float32),
                   (ProjectedBasis(Int32; L=8, N=2), ComplexF32),
                   (basis(L=8, N=4, k=1), ComplexF64),
                   (TranslationalFermionBasis(L=8, N=4, k=1), ComplexF64),
                   (basis(L=8, base=3, N=8, k=1), ComplexF64))
        v = random_state(b; T)
        for cut in (1:4, 3:5, [7, 3, 5, 1], Int[], collect(1:length(b)))
            expected = svdvals(EDKit.schmidt(v, cut, b))
            s = EDKit.ent_spec(v, cut, b)
            @test eltype(s) === eltype(expected)
            @test length(s) == length(expected)
            @test issorted(s; rev=true)
            @test s ≈ expected
            @test ent_S(v, cut, b) ≈ EDKit.entropy(expected.^2) atol=64eps(real(T))
        end
    end

    b = ProjectedBasis(L=8, N=2)
    v = zeros(Float32, size(b, 1))
    @test EDKit.ent_spec(v, 1:4, b) == zeros(Float32, 16)
    @test eltype(EDKit.ent_spec(v, 1:4, b)) === Float32
    @test ent_S(v, 1:4, b) == 0
    @test ent_S(v, 1:4, b; α=0, cutoff=-1) ≈ log(16)

    # Nonzero amplitudes at different total charges can contribute new singular
    # values, even at magnitudes too small for a default approximate comparison.
    b = ProjectedBasis(L=6, f=dgt -> sum(dgt) in (1, 3))
    v = zeros(size(b, 1))
    v[findfirst(==(0b100110 + 1), b.I)] = 1
    v[findfirst(==(0b000100 + 1), b.I)] = 1e-18
    @test EDKit.ent_spec(v, 1:3, b)[2] ≈ 1e-18

    b = FlipBasis(L=6, p=1)
    v = zeros(size(b, 1))
    v[1] = 1
    @test EDKit.ent_spec(v, 1:3, b) ≈ [inv(sqrt(2)), inv(sqrt(2)), zeros(6)...]

    b = SpinlessFermionBasis(Int128; L=72, N=1)
    v = fill(inv(sqrt(72)), size(b, 1))
    @test EDKit.ent_spec(v, [72, 1], b) ≈ [sqrt(70/72), sqrt(2/72), 0, 0]
    @test ent_S(v, 1:36, b; α=0, cutoff=-1) ≈ log(37)
end

@testset "Schmidt coordinates for encoded and mixed-radix states" begin
    for b in (basis(L=6, N=3, k=1), TranslationParityBasis(L=6,N=3,p=-1),
              TranslationalBasis(L=5,base=3,N=4,k=1))
        x = random_state(b)
        full = TensorBasis(L=length(b), base=b.B)
        v = sector_embedding(b) * x
        for cut in (Int[], [1], 2:3, length(b)-1:length(b), collect(1:length(b)))
            expected = EDKit.schmidt(v, cut, full)
            @test EDKit.schmidt(x, cut, b) ≈ expected
            @test rdm(x, cut, b) ≈ expected * expected'
        end
    end

    b = MixedTensorBasis(dims=[2,1,3,2])
    x = Int8.(1:12)
    for cut in (Int[], [1], [2], 2:3, [4], [4,1], collect(1:4))
        M = EDKit.schmidt(x, cut, b)
        other = setdiff(1:4, cut)
        dims = b.B
        ref = zeros(Int, prod(dims[cut]), prod(dims[other]))
        for i in eachindex(x)
            digits = EDKit.change!(similar(b.dgt), i; base=dims)
            ref[index(digits[cut];base=dims[cut]), index(digits[other];base=dims[other])] = x[i]
        end
        @test M == ref
        @test eltype(M) == Int
    end
end
