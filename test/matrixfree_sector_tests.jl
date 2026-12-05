using EDKit
using LinearAlgebra
using Random
using SparseArrays
using Test

@testset "Prepared symmetry-sector action" begin
    rng = MersenneTwister(1862)
    bond = spin((0.7, "xx"), (0.7, "yy"), (0.3, "zz"), (0.2, "xy"), (-0.2, "yx"))

    @testset "Momentum and short orbits" begin
        L = 8
        for build_basis in (basis, TranslationalBasis), k in (0, 2)
            B = build_basis(; L, N=4, k)
            E = EDKit.basis_embedding(B)
            @test any(B.R .> sqrt(L)) # Includes shortened translation orbits.

            H = trans_inv_operator(bond, 1:2, B)
            H_full = trans_inv_operator(bond, 1:2, TensorBasis(; L))
            A = matrixfree(H)
            @test A.kernel isa EDKit._SectorPlan
            @test A.kernel.sources isa EDKit._SectorRepresentatives
            reference = E' * sparse(H_full) * E
            x = randn(rng, ComplexF64, size(B, 2))
            @test A(x) ≈ reference * x
            @test A * hcat(x, conj(x)) ≈ reference * hcat(x, conj(x))
            y = copy(x)
            mul!(y, A, x, 1.4 - 0.2im, -0.8)
            @test y ≈ (1.4 - 0.2im) * (reference * x) - 0.8x

            # A single oriented bond need not commute with translations.
            defect = spin((1.0, "+-"), (0.2im, "z1"), (0.1, "x1"))
            V = operator(defect, [L, 1], B)
            V_full = operator(defect, [L, 1], TensorBasis(; L))
            A_defect = matrixfree(V)
            @test A_defect.kernel.sources isa EDKit._SectorOrbitMembers
            @test A_defect * x ≈ E' * (sparse(V_full) * (E * x))
        end
    end

    @testset "Two-dimensional momentum" begin
        Lx, Ly = 3, 4
        L = Lx * Ly
        site(x, y) = x + Lx * (y - 1)
        tx = [site(mod1(x + 1, Lx), y) for y in 1:Ly for x in 1:Lx]
        ty = [site(x, mod1(y + 1, Ly)) for y in 1:Ly for x in 1:Lx]
        sites = vcat([[i, tx[i]] for i in 1:L], [[i, ty[i]] for i in 1:L])
        mats = vcat(fill(bond, L), fill(0.9bond, L))
        B = basis(; L, N=5, symmetries=[(tx, 1), (ty, 1)])
        E = EDKit.basis_embedding(B)
        H = operator(mats, sites, B)
        A = matrixfree(H)
        H_full = operator(mats, sites, TensorBasis(; L))
        x = randn(rng, ComplexF64, size(B, 2))
        @test A.kernel.sources isa EDKit._SectorRepresentatives
        @test A.kernel.destination.states isa EDKit._FixedBinaryLookup
        @test A * x ≈ E' * (sparse(H_full) * (E * x))

        y = similar(x)
        mul!(y, A, x)
        @test (@allocated mul!(y, A, x)) <= 2048
    end

    @testset "Fermion momentum with boundary signs" begin
        L = 8
        B = TranslationalFermionBasis(; L, N=4, k=1)
        E = EDKit.basis_embedding(B)
        hopping = trans_inv_fermion_operator("+-", [1, 3], B)
        H = hopping + hopping'
        hop_full = trans_inv_fermion_operator("+-", [1, 3], TensorBasis(; L))
        A = matrixfree(H)
        x = randn(rng, ComplexF64, size(B, 2))
        @test A.kernel.sources isa EDKit._SectorOrbitMembers
        @test A * x ≈ E' * (sparse(hop_full + hop_full') * (E * x))
    end

    @testset "Qutrit momentum and local disorder" begin
        L, base = 5, 3
        T = TensorBasis(; L, base)
        exchange = spin((0.6, "xx"), (0.6, "yy"), (0.3, "zz"); D=base)
        defect = sparse([2, 7, 8], [1, 5, 6], [0.2, -0.7im, 0.3 + 0.2im], 9, 9)

        for build_basis in (basis, TranslationalBasis)
            B = build_basis(; L, base, k=1)
            E = EDKit.basis_embedding(B)
            H = trans_inv_operator(exchange, 1:2, B)
            H_full = trans_inv_operator(exchange, 1:2, T)
            A = matrixfree(H)
            @test A.kernel isa EDKit._SectorPlan
            @test A.kernel.terms isa Vector{<:EDKit._RadixTerm}
            @test A.kernel.sources isa EDKit._SectorRepresentatives

            x = randn(rng, ComplexF64, size(B, 2))
            @test A * x ≈ E' * (sparse(H_full) * (E * x))

            H_disorder = H + operator(defect, [L, 2], B)
            H_full_disorder = H_full + operator(defect, [L, 2], T)
            A_disorder = matrixfree(H_disorder)
            @test A_disorder.kernel.sources isa EDKit._SectorOrbitMembers
            @test A_disorder * x ≈ E' * (sparse(H_full_disorder) * (E * x))
        end

        dilute = basis(; L=17, base, N=2, k=1)
        H = trans_inv_operator(exchange, 1:2, dilute)
        A = matrixfree(H)
        @test A.kernel.destination.states isa EDKit._SectorHash
        x = randn(rng, ComplexF64, size(H, 2))
        @test A * x ≈ sparse(H) * x
    end

    @testset "Bounded lookup on dilute and wide sectors" begin
        L = 8sizeof(Int) - 2
        B = basis(; L, N=2, k=1)
        H = trans_inv_operator(bond, 1:2, B)
        A = matrixfree(H)
        @test A.kernel.destination.states isa EDKit._SectorHash
        @test Base.summarysize(A.kernel) < 2^20
        x = randn(rng, ComplexF64, size(B, 2))
        @test A * x ≈ sparse(H) * x

        wide = basis(Int128; L=L + 3, N=1, k=1)
        wide_H = trans_inv_operator(bond, 1:2, wide)
        wide_A = matrixfree(wide_H)
        @test wide_A.kernel isa EDKit.Operator
        wide_x = ones(ComplexF64, size(wide, 2))
        @test wide_A * wide_x ≈ sparse(wide_H) * wide_x
    end
end

@testset "Grouped binary local terms" begin
    rng = MersenneTwister(501)
    L = 16

    # The wrapped bond stays separate. The remaining unsorted supports
    # share a window and include both odd and even Jordan–Wigner strings.
    sites = [[L, 1], [L-4, L], [L-2, L-4], [L-5, L-2], [L-3, L]]
    B = TranslationalFermionBasis(; L, N=8, k=1)
    H = sum(fermion_operator("+-", s, B) for s in sites)
    A = matrixfree(H)
    x = randn(rng, ComplexF64, size(B, 2))
    @test A * x ≈ sparse(H) * x
    @test length(A.kernel.terms) < length(H)

    # A local sum in the matrix coefficient type could overflow even when
    # the action on a Float64 state is finite. All four terms generate the
    # same transition, with different support lists.
    Bfixed = ProjectedBasis(; L=13, N=6)
    sites = [[12, 10], [10, 12], [12, 10, 11], [10, 12, 13]]
    for (coefficient, amplitude) in ((Int8(100), 1.0), (2.0f38, 1.0), (1.0e308, 1.0e-200))
        bond = sparse([2, 3], [3, 2], fill(coefficient, 2), 4, 4)
        extended_bond = kron(bond, spdiagm(fill(one(coefficient), 2)))
        H = operator([bond, bond, extended_bond, extended_bond], sites, Bfixed)
        x = fill(amplitude, size(Bfixed, 2))
        expected = H * x
        @test all(isfinite, expected) && any(!iszero, expected)
        @test matrixfree(H) * x ≈ expected
    end

    # Wider arithmetic can retain small terms between cancelling Float64
    # contributions. The prepared sector falls back to its local tables.
    Bwide = basis(; L, N=8, k=1)
    bond = sparse([2, 3], [3, 2], ones(2), 4, 4)
    extended_bond = kron(bond, spdiagm(ones(2)))
    Hw = operator([1e16bond, bond, -1e16extended_bond, extended_bond],
                  [[15, 13], [13, 15], [15, 13, 14], [13, 15, 16]], Bwide)
    Aw = matrixfree(Hw)
    xw = Complex{BigFloat}.(randn(rng, ComplexF64, size(Bwide, 2)))
    expected = Hw * xw
    @test norm(expected) > 1
    @test isapprox(Aw * xw, expected; rtol=1e-14)
    @test length(Aw.kernel.terms) < length(Hw)
end
