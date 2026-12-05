using EDKit, LinearAlgebra, Random, SparseArrays, Test

@testset "Prepared binary product operators" begin
    rng = MersenneTwister(726)
    function check_prepared(H)
        prepared = matrixfree(H)
        M = Matrix(H)
        x = randn(rng, ComplexF64, size(H, 2))
        y = randn(rng, ComplexF64, size(H, 1))
        X = randn(rng, ComplexF64, size(H, 2), 3)
        α, β = 0.4 - 0.7im, -0.5 + 0.2im
        @test prepared * x ≈ M * x
        @test prepared * X ≈ M * X
        @test mul!(copy(y), prepared, x, α, β) ≈ α * (M * x) + β * y
    end

    # Nonsymmetric complex coefficients, discontiguous and permuted supports,
    # and a scalar term exercise plain transpose and the site ordering.
    local_term = randn(rng, ComplexF64, 8, 8)
    bond = spin((0.7, "xx"), (0.7, "yy"), (1.1, "zz"))
    B = TensorBasis(L=6)
    H = operator([local_term, Matrix(bond), fill(0.5im, 1, 1)], [[4, 1, 6], [2, 3], Int[]], B)
    check_prepared(H)

    Bfixed = ProjectedBasis(L=10, N=5)
    # The general local term includes transitions that leave the charge sector.
    check_prepared(trans_inv_operator(bond, 2, Bfixed) + operator(local_term, [9, 3, 1], Bfixed))
    Bfiltered = ProjectedBasis(L=6, N=3, f=d -> d[1] + d[2] < 2)
    check_prepared(operator(local_term, [2, 5, 1], DoubleBasis(B, Bfiltered)))
    check_prepared(operator(local_term, [2, 5, 1], DoubleBasis(Bfiltered, B)))

    Bempty = ProjectedBasis(L=6, N=3, f=_ -> false)
    Hempty = operator(local_term, [2, 5, 1], DoubleBasis(B, Bempty))
    @test matrixfree(Hempty) * ComplexF64[] == zeros(ComplexF64, size(B, 1))

    F1, F2 = SpinlessFermionBasis(L=7, N=2), SpinlessFermionBasis(L=7, N=3)
    check_prepared(fermion_operator("+", 6, DoubleBasis(F2, F1)))
    check_prepared(fermion_operator("+-", [7, 2], F2) + fermion_operator("n", 4, F2))
    Fspin = SpinfulFermionBasis(L=4, N=(1, 2))
    check_prepared(fermion_operator("+-", [8, 5], Fspin))

    # Exercise the cached diagonal, complete fixed-weight lookup, and
    # separable species ranks without allocating dense many-body matrices.
    L = 13
    Hdiag = trans_inv_operator(bond, 2, ProjectedBasis(L=L, N=6))
    xdiag = randn(rng, ComplexF64, size(Hdiag, 2))
    @test matrixfree(Hdiag) * xdiag ≈ sparse(Hdiag) * xdiag
    Fsparse = SpinfulFermionBasis(L=16, N=(2, 2))
    Hspecies = fermion_operator("+-", [32, 17], Fsparse) + fermion_operator("+-", [1, 20], Fsparse)
    xspecies = randn(rng, ComplexF64, size(Hspecies, 2))
    @test matrixfree(Hspecies) * xspecies ≈ sparse(Hspecies) * xspecies

    Hone = operator(sparse(local_term), [3, 8, 1], Hdiag.B)
    @test Hone * xdiag ≈ sparse(Hone) * xdiag
    Hone.I[1][1] = 7
    nonzeros(Hone.M[1])[1] *= 5
    expected_one = sparse(Hone) * xdiag
    @test Hone * xdiag ≈ expected_one
    @test mul!(similar(xdiag), Hone, xdiag) ≈ expected_one

    Bnumeric = ProjectedBasis(L=13, N=6)
    supports = [[i] for i in 1:4]
    diagonal_op(values) = operator([Diagonal(fill(v, 2)) for v in values], supports, Bnumeric)
    for (coefficients, element_type) in (
        (fill(Int8(100), 4), Float64),
        (Float32[1e8, 1, -1e8, 1], Float64),
        (Float64[1e16, 1, -1e16, 1], BigFloat),
    )
        Hnumeric = diagonal_op(coefficients)
        input = ones(element_type, size(Hnumeric, 2))
        @test matrixfree(Hnumeric) * input == Hnumeric * input
    end
    Hoverflow = diagonal_op(fill(1e308, 4))
    small_input = fill(1e-308, size(Hoverflow, 2))
    @test matrixfree(Hoverflow) * small_input == Hoverflow * small_input

    Bwide = ProjectedBasis(UInt128; L=60, N=1)
    check_prepared(operator(local_term, [60, 1, 32], Bwide))

    Hsnapshot = operator(sparse(local_term), [4, 1, 6], B)
    prepared = matrixfree(Hsnapshot)
    x = randn(rng, ComplexF64, size(Hsnapshot, 2))
    expected = Hsnapshot * x
    Hsnapshot.I[1][1] = 3
    nonzeros(Hsnapshot.M[1])[1] *= 7
    @test prepared * x ≈ expected
    @test !(Hsnapshot * x ≈ expected)
end
