@testset "Operator search exclusion norms" begin
    d = 8
    X = sparse([1, 2], [2, 1], [1.0, 1.0], d, d)
    Y = sparse([1, 2], [2, 1], ComplexF64[-im, im], d, d)
    Z = sparse([1, 2], [1, 2], [1.0, -1.0], d, d)
    P = sparse([3], [3], [1.0], d, d)
    ψ = [1.0; zeros(d - 1)]
    rtol = 1e-10

    for storage in (Matrix, sparse)
        x, y, z, p = storage.((X, Y, Z, P))
        searches = (
            (ops; kwargs...) -> conserved_operators(x, ops; kwargs...),
            (ops; kwargs...) -> eigenstate_operators(ops, ψ; metric=:operator, kwargs...),
        )
        for search in searches
            ops = [x, z]
            reference = search(ops)
            for excluded in (x + 1e12y, x + 1e12p, y, zero(y))
                result = search(ops; exclude=[excluded])
                @test result.excluded_rank == 0
                @test result.values ≈ reference.values atol=1e-12
                @test result.singular_values ≈ reference.singular_values
                @test result.discarded == reference.discarded
            end

            # Keep the rank decision invariant under rescaling, even when the
            # unnormalized Frobenius norm overflows at the largest amplitude.
            for amplitude in (1e-200, 1.0, 1.5e308), (factor, expected) in ((0.99, 0), (1.01, 1))
                excluded = amplitude * ((factor * rtol) * x + y)
                result = search(ops; exclude=[excluded], rtol)
                @test result.excluded_rank == expected
                @test result.vectors' * result.overlap * result.vectors ≈ I atol=1e-12
                @test length(result.values) == result.rank - expected
            end

            @test search(ops; exclude=[x + y]).excluded_rank == 1
            @test search([x, z, y]; exclude=[y]).excluded_rank == 1
            @test_throws ArgumentError search([x]; exclude=[x])

            # Real coefficients constrain only the real part of the overlap.
            excluded = x + im * z
            extended = [x, z, p]
            real_fit = search(extended; exclude=[excluded])
            complex_fit = search(extended; exclude=[excluded], coefficients=:complex)
            @test real_fit.excluded_rank == complex_fit.excluded_rank == 1
            overlaps(fit) = [dot(excluded, sum(c .* extended)) / d for c in eachcol(fit.vectors)]
            @test norm(real.(overlaps(real_fit))) < 1e-12
            @test norm(imag.(overlaps(real_fit))) > 0.1
            @test norm(overlaps(complex_fit)) < 1e-12
        end

        # The candidate SVD still reports the dimension of the original
        # real representation when the list is wider than the metric map.
        sx, sy, sz = map(o -> storage(o[1:2, 1:2]), (X, Y, Z))
        wide = [sx, 2sx, 3sx, 4sx, 5sx, sz, zero(sx)]
        for fit in (conserved_operators(sx, wide; exclude=[sy]),
                    eigenstate_operators(wide, ψ[1:2]; metric=:operator, exclude=[sy]))
            @test fit.rank == 2
            @test fit.singular_values ≈ [sqrt(5), 1, 0, 0] atol=1e-12
            @test size(fit.discarded) == (7, 5)
        end
    end

    # CSC exclusions can have dense imaginary support but only a few real
    # coordinates for the overlap. Even one such exclusion stays packed.
    excluded = sparse([ComplexF64(im * sign(i - j)) for i in 1:d, j in 1:d]) + X
    @test nnz(excluded) > d^2 ÷ 2
    @test EDKit._sparse_search_matrix(excluded) isa Matrix
    materialized = EDKit._sparse_search_matrix(excluded; real_support=true)
    @test materialized isa SparseMatrixCSC
    B = EDKit._packed_search_columns([X, Z, materialized], true, inv(sqrt(d)); embed=false)
    @test size(B) == (4, 3)
    fit = conserved_operators(X, [X, Z]; exclude=[excluded])
    @test fit.excluded_rank == 1
    @test fit.values ≈ [4.0]
end
