@testset "Matrix-free mixed-radix product coordinates" begin
    rng = MersenneTwister(827)
    @testset "Mixed dimensions and reordered supports" begin
        basis = MixedTensorBasis(dims=[2, 1, 3, 2, 4])
        local_terms = [sprand(rng, ComplexF64, 8, 8, 0.45),
                       sprand(rng, ComplexF64, 6, 6, 0.35),
                       sparse(reshape(ComplexF64[1 + im], 1, 1))]
        H = operator(local_terms, [[5, 2, 1], [3, 4], Int[]], basis)
        plan = matrixfree(H)
        expected = sparse(H)
        x = randn(rng, ComplexF64, size(H, 2))
        X = randn(rng, ComplexF64, size(H, 2), 3)
        @test plan * x ≈ expected * x
        @test plan * X ≈ expected * X

        y = randn(rng, ComplexF64, size(H, 1))
        Y = randn(rng, ComplexF64, size(H, 1), 3)
        α, β = 0.4 - 0.2im, -0.2 + 0.3im
        reference_y = α * (expected * x) + β * y
        reference_Y = α * (expected * X) + β * Y
        @test mul!(y, plan, x, α, β) ≈ reference_y
        @test mul!(Y, plan, X, α, β) ≈ reference_Y

        # Preparing a plan copies local coefficients, including complex values.
        nonzeros(H.M[1]) .*= 2
        @test plan * x ≈ expected * x
    end

    @testset "Full and projected qutrit spaces" begin
        full = TensorBasis(L=4, base=3)
        source = ProjectedBasis(Int32; L=4, base=3, N=3)
        target = ProjectedBasis(UInt64; L=4, base=3, N=2)
        raise = sparse([2, 3], [1, 2], [1 + 2im, -3im], 3, 3)
        pair = sparse([2, 7, 3], [1, 4, 5], [2im, 1, -1im], 9, 9)
        for basis in (full, source, DoubleBasis(target, source),
                      DoubleBasis(full, source), DoubleBasis(target, full))
            H = operator([raise, pair], [[2], [4, 1]], basis)
            plan = matrixfree(H)
            x = randn(rng, ComplexF64, size(H, 2))
            @test plan * x ≈ sparse(H) * x
        end

        empty_sector = ProjectedBasis(L=4, base=3, N=9)
        H = operator(raise, [2], DoubleBasis(target, empty_sector))
        @test matrixfree(H) * ComplexF64[] == zeros(ComplexF64, size(target, 1))

        source = ProjectedBasis(Int32; L=9, base=3, N=9, f=d -> d[1] != 0)
        target = ProjectedBasis(UInt64; L=9, base=3, N=8, f=d -> d[end] != 2)
        H = operator(raise, [4], DoubleBasis(target, source))
        x = randn(rng, ComplexF64, size(H, 2))
        @test matrixfree(H) * x ≈ sparse(H) * x
    end

    @testset "Wide projected labels" begin
        exchange = sparse([6, 8], [8, 6], [1 + im, 2 - im], 9, 9)
        for dtype in (UInt128, BigInt)
            basis = ProjectedBasis(dtype; L=45, base=3, N=1)
            @test first(basis.I) > typemax(UInt64)
            H = operator(exchange, [45, 1], basis)
            x = randn(rng, ComplexF64, size(H, 2))
            @test matrixfree(H) * x ≈ sparse(H) * x
        end
    end
end
