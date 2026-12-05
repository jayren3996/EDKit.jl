@testset "Character cancellation in conserved-operator inputs" begin
    for k in (-1, 1)
        L = 6
        b = basis(; L, N=3, k, threaded=false)
        i, j = 2, 1
        state = similar(b.dgt)
        EDKit.change!(b, i, state)
        destinations = map(0:2) do _
            id = EDKit.index(state; base=b.B)
            circshift!(state, 1)
            id
        end

        # These transitions have a common orbit normalization, and
        # 1 - ζ + ζ² vanishes at either primitive sixth root.
        null = operator(sparse(destinations, fill(b.I[j], 3), [im, -im, im], 2^L, 2^L),
                        1:L, b)
        @test iszero(EDKit._search_phase_refinement(null))
        H = spdiagm(0 => Float64.(1:size(b, 1)))
        @test_throws ArgumentError conserved_operators(H, [null]; coefficients=:complex)
        tiny = operator(sparse([b.I[i]], [b.I[j]], [1e-18], 2^L, 2^L), 1:L, b)
        setprecision(BigFloat, 32) do
            # The sixth-root identity leaves this nonzero constant remainder.
            polynomial = [Rational{BigInt}(1e-18)]
            @test isnothing(EDKit._search_evaluate_phase_once(ComplexF64, polynomial, 12, L^2))
            if VERSION >= v"1.12"
                @test EDKit._search_phase_refinement(null + tiny)[i, j] ≈ 1e-18 / L rtol=1e-14 atol=0
            else
                @test_throws r"nonzero projected entry.*Increase the caller's BigFloat precision" conserved_operators(
                    H, [null + tiny]; coefficients=:complex)
            end
        end
        for epsilon in (1e-18, 1e-60)
            tiny = operator(sparse([b.I[i]], [b.I[j]], [epsilon], 2^L, 2^L), 1:L, b)
            projected = EDKit._search_phase_refinement(null + tiny)
            @test nnz(projected) == 1
            @test projected[i, j] ≈ epsilon / L rtol=1e-14 atol=0
            result = conserved_operators(H, [H, null, null + tiny]; coefficients=:complex)
            @test result.rank == 2
            @test result.discarded[:, 1] == [0, 1, 0]
            @test result.values ≈ [0, 1] atol=1e-14
            @test conserved_operators(H, [H, tiny]; coefficients=:complex,
                                      exclude=[null]).excluded_rank == 0
        end
    end
end

@testset "Phase refinement fallback" begin
    legacy = TranslationalBasis(L=6, N=3, k=1, threaded=false)
    modern = basis(L=6, N=3, k=1, threaded=false)
    for o in (operator(spin("z"), [1], legacy),
              operator(Complex{BigFloat}.(spin("z")), [1], modern))
        raw = sparse(o)
        @test EDKit._search_phase_refinement(o, raw) === raw
    end
end
