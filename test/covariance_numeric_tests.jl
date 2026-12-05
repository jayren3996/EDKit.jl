@testset "Integer Majorana occupations" begin
    for T in (Bool, Int, UInt64, UInt128, BigInt)
        cm = covariancematrix(T[1, 0])
        @test cm.Γ == -cm.Γ'
        @test diag(fermioncorrelation(cm, 1)) == [1, 0]
        @test eltype(cm.Γ) === (T === BigInt ? BigFloat : Float64)
    end

    @test diag(fermioncorrelation(covariancematrix([-1, 2]), 1)) == [-1, 2]
    @test diag(fermioncorrelation(covariancematrix(UInt128[typemax(UInt128)]), 1)) ==
        Float64[typemax(UInt128)]
    @test eltype(covariancematrix(Integer[big(1), 0]).Γ) === BigFloat
    @test eltype(covariancematrix(sparsevec([1], Integer[big(1)], 2)).Γ) === BigFloat
    @test size(covariancematrix(Integer[]).Γ) == (0, 0)
end

@testset "Numeric types in quadratic Lindblad generators" begin
    amplitude = 12
    t = 0.001
    vacuum = covariancematrix(UInt[0])
    occupied = covariancematrix(UInt[1])
    for storage in (identity, sparse)
        H = storage(zeros(Int8, 2, 2))
        L = storage(reshape(Int8[amplitude, 0], 2, 1))
        M = [storage(Int8[0 amplitude; -amplitude 0])]

        dephasing = quadraticlindblad(H, storage(zeros(Int8, 2, 0)), M)
        @test iszero(dephasing * vacuum.Γ)
        flips = quadraticlindblad(H, L, M)
        @test only(fermioncorrelation(flips(vacuum, t; order=18), 1)) ≈
            -expm1(-2amplitude^2 * t) / 2 atol=1e-13
        loss_jump = storage(reshape(Complex{Int8}[amplitude, -amplitude*im], 2, 1))
        loss = quadraticlindblad(H, loss_jump, M)
        abstract_loss_jump = convert(AbstractMatrix{Complex{Integer}}, loss_jump)
        for generator in (loss, quadraticlindblad(H, abstract_loss_jump, M))
            @test only(fermioncorrelation(generator(occupied, t; order=18), 1)) ≈
                exp(-4amplitude^2 * t) atol=1e-13
        end

        for T in (Float32, BigFloat, Rational{Int})
            HT = storage(zeros(T, 2, 2))
            LT = storage(reshape(Complex{T}[1, -im], 2, 1))
            MT = [storage(T[0 2; -2 0])]
            generator = quadraticlindblad(HT, LT, MT)
            @test (eltype(generator.X), eltype(generator.Y), eltype(only(generator.Z))) == (T, T, T)
        end

        for T in (Integer, Real, Number)
            abstract_jump = storage(reshape(T[Int8(amplitude), Int8(0)], 2, 1))
            @test quadraticlindblad(H, abstract_jump).X[1, 1] == -2amplitude^2
        end
    end

    mixed_jump = reshape(Union{Int8,UInt8}[Int8(-amplitude), UInt8(0)], 2, 1)
    @test quadraticlindblad(zeros(2, 2), mixed_jump).X[1, 1] == -2amplitude^2

    k = big(1) << 512
    for T in (BigInt, Integer, Complex{Integer})
        @test quadraticlindblad(zeros(BigInt, 2, 2), T[k + 1 -k; 1 1]).X[1, 2] == -2
    end
end
