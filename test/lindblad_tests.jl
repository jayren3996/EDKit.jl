@testset "Density-matrix expectation contracts general complex operators" begin
    ρ = densitymatrix(ComplexF64[1 im; -im 3] / 4)
    O = ComplexF64[1 2+3im; 4-2im -5im]
    @test expectation(O, ρ) ≈ tr(O * ρ.ρ)
    @test expectation(sparse(O), ρ) ≈ tr(O * ρ.ρ)
    @test expectation(Hermitian(O), ρ) isa Real
    @test expectation(Hermitian(O), ρ) ≈ real(tr(Hermitian(O) * ρ.ρ))
end

@testset "Lindblad Dynamics" begin
    @testset "Empty jump list reduces to unitary evolution" begin
        H = ComplexF64[0 1; 1 0]
        lb = lindblad(H, Matrix[])
        dm = densitymatrix(ComplexF64[1.0, 0.0])

        dt = 0.05
        evolved = lb(dm, dt, order = 8)
        U = exp(-1im * H * dt)
        expected = U * dm.ρ * U'
        @test evolved.ρ ≈ expected atol = 1e-12
    end

    @testset "Integer input to the Taylor stepper" begin
        H = zeros(Int, 2, 2)
        jump = [0 1; 0 0]
        lb = lindblad(H, [jump])
        ρ = [1 1; 1 1]
        @test lb * ρ ≈ [1 -0.5; -0.5 -1]
        dm = densitymatrix([0, 1])
        @test lb(dm, 0.1; order=8).ρ ≈ [1-exp(-0.1) 0; 0 exp(-0.1)]
    end

    @testset "Single-Site Amplitude Damping" begin
        γ = 0.4
        jump = sqrt(γ) * ComplexF64[0 1; 0 0]
        lb = lindblad(zeros(ComplexF64, 2, 2), [jump])
        dm = densitymatrix(ComplexF64[0.0, 1.0])

        dt = 0.02
        steps = 50
        projector_excited = ComplexF64[0 0; 0 1]
        projector_ground = ComplexF64[1 0; 0 0]

        for _ in 1:steps
            dm = lb(dm, dt, order = 8)
        end

        t = dt * steps
        p_excited = real(expectation(projector_excited, dm))
        p_ground = real(expectation(projector_ground, dm))

        @test tr(dm.ρ) ≈ 1.0 atol = 1e-10
        @test minimum(eigvals(Hermitian(dm.ρ))) ≥ -1e-10
        @test p_excited ≈ exp(-γ * t) atol = 5e-5
        @test p_ground ≈ 1 - exp(-γ * t) atol = 5e-5
    end

    @testset "Quadratic and Many-Body XX Loss Match" begin
        function quadratic_chain(L, r, a, b, c)
            H1 = zeros(2L, 2L)
            for i in 1:L-1
                H1[i, i + 1 + L] = 2r[i]
                H1[i + 1 + L, i] = -2r[i]
                H1[i + 1, i + L] = 2r[i]
                H1[i + L, i + 1] = -2r[i]
            end

            L1 = zeros(ComplexF64, 2L, L)
            for i in 1:L
                L1[i, i] = a[i]
                L1[i + L, i] = b[i]
            end

            M1 = Matrix{Float64}[]
            for i in 1:L
                mat = zeros(2L, 2L)
                mat[i, i + L] = c[i] / 2
                mat[i + L, i] = -c[i] / 2
                push!(M1, mat)
            end

            ql = quadraticlindblad(H1, L1, M1)
            occ = [mod(i, 2) for i in 1:L]
            cm = covariancematrix(occ)
            ql, cm
        end

        function manybody_chain(L, r, a, b, c)
            mats = [spin((r[i], "XX"), (r[i], "YY"), D = 2) for i in 1:L-1]
            inds = [[i, i + 1] for i in 1:L-1]
            H = Array(operator(mats, inds, L))

            jumps = Matrix{ComplexF64}[]
            for i in 1:L
                string_z = if i == 1
                    Matrix{Float64}(I, 1, 1)
                elseif i == 2
                    [-1.0 0.0; 0.0 1.0]
                else
                    reduce(kron, fill([-1.0 0.0; 0.0 1.0], i - 1))
                end
                local_jump = spin((a[i], "X"), (b[i], "Y"), D = 2)
                right_eye = Matrix{Float64}(I, 2^(L - i), 2^(L - i))
                push!(jumps, kron(string_z, local_jump, right_eye))
            end
            for i in 1:L
                push!(jumps, Array(operator(c[i] * spin("Z"), [i], L)))
            end

            lb = lindblad(H, jumps)
            pattern = [mod(i - 1, 2) for i in 1:L]
            dm = densitymatrix(index(pattern), L)
            lb, dm
        end

        function densities(dm, L)
            vals = zeros(L)
            for i in 1:L
                n̂ = Hermitian(Array(operator([1.0 0.0; 0.0 0.0], [i], L)))
                vals[i] = expectation(n̂, dm)
            end
            vals
        end

        L = 4
        r = [0.7, 0.4, 0.6]
        a = ComplexF64[0.2, 0.1, 0.25, 0.15]
        b = ComplexF64[0.0, 0.05im, 0.0, -0.03im]
        c = [0.1, 0.0, 0.08, 0.0]

        ql, cm = quadratic_chain(L, r, a, b, c)
        lb, dm = manybody_chain(L, r, a, b, c)

        dt = 0.01
        steps = 12
        for _ in 1:steps
            cm = ql(cm, dt, order = 8)
            dm = lb(dm, dt, order = 8)
        end

        n_quadratic = real.(diag(fermioncorrelation(cm, 1)))
        n_manybody = densities(dm, L)

        @test tr(dm.ρ) ≈ 1.0 atol = 1e-8
        @test norm(n_manybody - n_quadratic) ≤ 1e-5
    end

    @testset "Majorana form of triangular pairing input" begin
        A = ComplexF64[1 2+im; 0 -1+im]
        B = ComplexF64[0 1+im; 0 0]
        H = majoranaform(A, B)
        @test H == -transpose(H)
        @test H == majoranaform((A + A') / 2, (B - transpose(B)) / 2)

        Hpair = majoranaform(zeros(2, 2), B)
        cm = covariancematrix([1, 0])
        jumps = zeros(4, 0)
        for ql in (quadraticlindblad(Hpair, jumps), quadraticlindblad(Hpair, jumps, Matrix[]),
                   quadraticlindblad(Hpair, jumps, Matrix{Float64}[]))
            @test iszero(ql * cm.Γ)
            @test ql(cm, 0.1; order=8).Γ ≈ cm.Γ
            vacuum = ql(covariancematrix([0, 0]), 0.1; order=8)
            @test diag(fermioncorrelation(vacuum, 1)) ≈ fill(sin(abs(B[1, 2]) * 0.1 / 2)^2, 2)
        end
    end

    @testset "Dense steady state requires a unique stationary mode" begin
        H = ComplexF64[-1 -2-im; -2+im 1]
        @test_throws r"a unique steady state is required" steadystate(H, Matrix[]; method=:dense)

        I2 = Matrix{Float64}(I, 2, 2)
        jump = [0 1; 0 0]
        A = LiouvillianMap(kron(H, I2), [kron(I2, jump)])
        @test iszero(A * kron(I2, [1 0; 0 0]))
        @test !iszero(A * kron(I2, [0 0; 0 1]))
        @test_throws r"a unique steady state is required" steadystate(A; return_diagnostics=true)

        dm, info = steadystate(zeros(2, 2), [jump]; return_diagnostics=true)
        @test info.converged
        @test info.min_eigenvalue ≈ eigmin(Hermitian(dm.ρ))
    end

    @testset "LiouvillianMap snapshots its inputs" begin
        for materialize in (identity, sparse)
            H = materialize([0 1; 1 0])
            jump = materialize([0 1; 0 0])
            jumps = [jump]
            ρ = [0 0; 0 1]
            A = LiouvillianMap(H, jumps)
            derivative = A * ρ
            @test derivative ≈ [1 -im; im -1]
            H[1, 2] = 2
            jump[1, 2] = 2
            empty!(jumps)
            @test A * ρ ≈ derivative
            @test iszero(tr(A * ρ))
        end
    end
end
