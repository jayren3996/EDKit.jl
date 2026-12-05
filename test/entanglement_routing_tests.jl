@testset "Adaptive projected binary Schmidt spectra" begin
    @testset "Complete and constrained charge sectors" begin
        for b in (ProjectedBasis(L=10, N=6),
                  ProjectedBasis(L=10, N=6, f=digits -> iszero(digits[1] * digits[end])),
                  SpinlessFermionBasis(L=10, N=2))
            v = random_state(b; T=ComplexF32)
            for cut in (1:5, [9, 5, 7, 3, 1], 1:2, Int[], 10:-1:1)
                expected = svdvals(EDKit.schmidt(v, cut, b))
                actual = EDKit.ent_spec(v, cut, b)
                @test eltype(actual) === Float32
                @test length(actual) == length(expected)
                @test issorted(actual; rev=true)
                @test actual ≈ expected
            end
        end
    end

    @testset "Coherence across charges" begin
        b = SpinlessFermionBasis(L=10, N=[1, 2])
        cut = [2, 4, 6, 8, 10]
        # The nonzero part of the coefficient matrix is [0 t; t 1].
        for t in (1.0, 1e-12)
            v = zeros(ComplexF64, size(b, 1))
            v[searchsortedfirst(b.I, 0b01 + 1)] = t
            v[searchsortedfirst(b.I, 0b10 + 1)] = t
            v[searchsortedfirst(b.I, 0b11 + 1)] = 1
            smax = (1 + sqrt(1 + 4t^2)) / 2
            s = EDKit.ent_spec(v, cut, b)
            @test s[1] ≈ smax
            @test s[2] ≈ t^2 / smax
            @test iszero(s[3:end])
        end
    end

    @testset "Dense basis with multiple available charges" begin
        b = SpinlessFermionBasis(L=8, N=[3, 4])
        v = random_state(b; T=Float32)
        fixed = copy(v)
        fixed[count_ones.(b.I .- 1) .!= 3] .= 0
        for state in (v, fixed, zero(v)), cut in ([7, 5, 3, 1], [2])
            expected = svdvals(EDKit.schmidt(state, cut, b))
            actual = EDKit.ent_spec(state, cut, b)
            @test eltype(actual) === Float32
            @test actual ≈ expected
            @test ent_S(state, cut, b; α=0, cutoff=-1) ≈ log(length(expected))
        end
        @test length(EDKit._schmidt_values(v, 1:4, b, false)) == 16
        @test length(EDKit._schmidt_values(fixed, 1:4, b, false)) == 10
        @test isempty(EDKit._schmidt_values(zero(v), 1:4, b, false))
    end

    @testset "Full and compact structural zero counts" begin
        dense = SpinlessFermionBasis(L=8, N=4)
        @test ent_S(zeros(size(dense, 1)), 1:4, dense; α=0, cutoff=-1) ≈ log(16)

        dilute = SpinlessFermionBasis(L=24, N=4)
        v = zeros(size(dilute, 1))
        v[1] = 1
        n = sum(q -> binomial(12, q), 0:4)
        @test ent_S(v, 1:12, dilute; α=0, cutoff=-1) ≈ log(n)

        wide = SpinlessFermionBasis(Int128; L=72, N=1)
        v = zeros(size(wide, 1))
        v[1] = v[end] = inv(sqrt(2))
        for cut in ([72, 2], [71, 1])
            @test EDKit.ent_spec(v, cut, wide) ≈ [inv(sqrt(2)), inv(sqrt(2)), 0, 0]
        end
        for cut in (1:36, 1:2:72)
            @test ent_S(v, cut, wide) ≈ log(2)
            @test ent_S(v, cut, wide; α=0, cutoff=-1) ≈ log(37)
        end

        empty = ProjectedBasis(L=5, f=_ -> false)
        @test EDKit.ent_spec(Float32[], [3, 1], empty) == zeros(Float32, 4)
        @test ent_S(Float32[], [3, 1], empty; α=0, cutoff=-1) == 0
    end
end
