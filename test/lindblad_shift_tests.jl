@testset "Many-body Lindblad energy offsets" begin
    @testset "Uniform offsets, represented gaps, and snapshots" begin
        ρ = ComplexF64[0.75 0.25-0.125im; 0.25+0.125im 0.25]
        jump = ComplexF64[0 0.5; 0 0]
        t = 0.2
        u = 2.0^60
        for storage in (identity, sparse, H -> Hermitian(sparse(triu(H)), :U)),
            (offset, gap) in ((u, 0.0), (-u, 256.0), (floatmax(Float64), 0.0)),
            dissipative in (false, true)

            H0 = ComplexF64[0 1-0.5im; 1+0.5im gap]
            H = storage(H0 + offset * I)
            jumps = dissipative ? [sparse(jump)] : SparseMatrixCSC{ComplexF64, Int}[]
            A = LiouvillianMap(H, jumps)
            lb = lindblad(H, jumps)
            Id = Matrix{ComplexF64}(I, 2, 2)
            G = -1im * (kron(Id, H0) - kron(transpose(H0), Id))
            if dissipative
                D = jump' * jump
                G += kron(conj(jump), jump) - (kron(Id, D) + kron(transpose(D), Id)) / 2
            end
            τ = iszero(gap) ? t : t / gap
            derivative = reshape(G * vec(ρ), 2, 2)
            state = reshape(exp(τ * G) * vec(ρ), 2, 2)

            @test A.H == H
            @test issparse(A.H) == issparse(H)
            H[1, 1] = 0
            @test A.H[1, 1] == offset
            @test A * ρ ≈ derivative atol=1e-13
            @test A * vec(ρ) ≈ vec(derivative) atol=1e-13
            @test lb * ρ ≈ derivative atol=1e-13
            @test lb(densitymatrix(ρ), τ; order=18).ρ ≈ state atol=1e-12
            @test lindblad_timeevolve(lb, ρ, τ; m_init=4).ρ ≈ state atol=1e-12
            cache = LindbladArnoldiCache(A, densitymatrix(ρ); m_init=4)
            @test lindblad_timeevolve!(cache, τ).ρ ≈ state atol=1e-12

            lb.H[1, 2] = 8
            @test norm(lb * ρ - derivative) > 1
            @test A * ρ ≈ derivative atol=1e-13
        end
    end

    @testset "Close levels within a broad spectrum" begin
        c = 2.0^60
        ρ = ComplexF64[0 0 0; 0 0.75 0.25+0.125im; 0 0.25-0.125im 0.25]
        Eclose = [0.0, c, nextfloat(c)]
        gap = Eclose[3] - c
        for (energies, reduced, exchange) in ((Eclose, [0.0, 0.0, gap], 0im),
                                              ([0.0, c, c], zeros(3), 1+0.5im),
                                              ([c, 2c, 2c], zeros(3), 1+0.5im),
                                              ([c, 0.0, 1.0], [0.0, 0.0, 1.0], 0im)),
            storage in (identity, sparse, H -> Hermitian(sparse(tril(H)), :L))

            H = ComplexF64[energies[1] 0 0; 0 energies[2] exchange;
                           0 conj(exchange) energies[3]]
            H0 = copy(H)
            for i in 1:3
                H0[i, i] = reduced[i]
            end
            derivative = -1im * (H0 * ρ - ρ * H0)
            τ = 0.2 / max(1, maximum(reduced))
            U = exp(-1im * τ * H0)
            state = U * ρ * U'
            jumps = Matrix{ComplexF64}[]
            A = LiouvillianMap(storage(H), jumps)
            lb = lindblad(storage(H), jumps)
            @test A * ρ ≈ derivative atol=1e-13
            @test lb * ρ ≈ derivative atol=1e-13
            @test lb(densitymatrix(ρ), τ; order=18).ρ ≈ state atol=1e-12
            @test lindblad_timeevolve(A, ρ, τ; m_init=4).ρ ≈ state atol=1e-12
        end
    end

    @testset "Finite products for overflowing energy differences" begin
        for T in (Float32, Float64)
            M = floatmax(T)
            H = Diagonal(T[M, -M])
            ρ = Complex{T}[0.75 0.25+0.125im; 0.25-0.125im 0.25]
            derivative = Complex{T}[0 (M/4)-(M/2)*im; (M/4)+(M/2)*im 0]
            jumps = Matrix{T}[]
            @test LiouvillianMap(H, jumps) * ρ == derivative
            @test lindblad(H, jumps) * ρ == derivative
            @test iszero(LiouvillianMap(H, jumps) * Diagonal(real.(diag(ρ))))
        end
    end

    @testset "Integer gaps are formed before conversion to floating point" begin
        for T in (Int64, UInt64)
            c = T(2)^60
            H = Diagonal(T[0, c, c + 1])
            ρ = [0.0 0 0; 0 0.5 0.25; 0 0.25 0.5]
            derivative = ComplexF64[0 0 0; 0 0 0.25im; 0 -0.25im 0]
            @test LiouvillianMap(H, Matrix{T}[]) * ρ == derivative
            @test lindblad(H, Matrix{T}[]) * ρ == derivative
        end
        lo, hi = typemin(Int64), typemax(Int64)
        H = Diagonal([hi, lo])
        ρ = [0.5 0.25; 0.25 0.5]
        amplitude = Float64(big(hi) - big(lo)) / 4
        derivative = ComplexF64[0 -amplitude*im; amplitude*im 0]
        @test LiouvillianMap(H, Matrix{Int64}[]) * ρ == derivative
        @test lindblad(H, Matrix{Int64}[]) * ρ == derivative
    end

    @testset "Structured Hamiltonians and generic element types" begin
        c = 2.0^60
        H0 = ComplexF64[0 1-0.5im; 1-0.5im 0]
        ρ = ComplexF64[0.75 0.25+0.125im; 0.25-0.125im 0.25]
        H = Symmetric(sparse(triu(H0 + c * I)), :U)
        jumps = Matrix{ComplexF64}[]
        @test LiouvillianMap(H, jumps) * ρ ≈ -1im * (H0 * ρ - ρ * H0)

        for H in (Number[0.25 2; 2 0.75], BigFloat[0.25 2; 2 0.75],
                  Diagonal(range(0.25, 0.75; length=2)))
            @test LiouvillianMap(H, jumps) * ρ ≈ -1im * (H * ρ - ρ * H)
        end
        H = [0.25 2; 2 0.75]
        @test LiouvillianMap(H, jumps) * Matrix{Number}(ρ) ≈ -1im * (H * ρ - ρ * H)
    end
end
