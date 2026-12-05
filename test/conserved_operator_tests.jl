@testset "Conserved and slow operators" begin
    B = TensorBasis(L=4, base=2)
    H = operator(spin("z"), [1], B)
    candidates = [operator(spin(s), [1], B) for s in ("z", "x", "y")]
    result = conserved_operators(H, candidates)
    @test result.values ≈ [0, 1, 1] atol=1e-12
    @test result.vectors' * result.overlap * result.vectors ≈ I
    @test norm(Matrix(H) * Matrix(candidates[1]) - Matrix(candidates[1]) * Matrix(H)) < 1e-12

    # Linear dependence and scaling must not introduce fake conserved charges.
    redundant = conserved_operators(H, [candidates[1], 2 * candidates[1], candidates[2]])
    @test length(redundant.values) == 2
    @test redundant.values ≈ [0, 1] atol=1e-12
    @test conserved_operators(H, [100 * candidates[1], candidates[2]]).values ≈ [0, 1] atol=1e-12

    # Complex coefficients can combine Hermitian candidates into a non-Hermitian eigenoperator.
    plus = [0.0 1; 0 0]
    minus = plus'
    complex_result = conserved_operators([1.0 0; 0 -1], [plus, minus]; coefficients=:complex)
    @test complex_result.values ≈ [4, 4]
    @test_throws ArgumentError conserved_operators([1.0 0; 0 -1], [plus])
    @test_throws ArgumentError conserved_operators(H, [0 * candidates[1]])
    @test_throws DimensionMismatch conserved_operators(H, [zeros(2, 2)])

    # Projected operators are multiplied in the constrained space itself.
    constraint(dgt) = all(i -> !(dgt[i] == 1 && dgt[mod1(i + 1, length(dgt))] == 1), eachindex(dgt))
    Bp = ProjectedBasis(L=5, f=constraint, threaded=false)
    Hp = trans_inv_operator(spin("x"), 1, Bp)
    cp = [trans_inv_operator(spin(s), length(s), Bp) for s in ("x", "z", "zz")]
    projected = conserved_operators(Hp, cp)
    @test minimum(abs, projected.values) < 1e-11
    @test projected.commutator[1, 1] ≈ 0 atol=1e-12

    # XXZ has a conserved range-three energy current, independent of H.
    L = 6
    Bxxz = TensorBasis(L=L, base=2)
    h = Matrix(spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz")))
    Hxxz = trans_inv_operator(h, 2, Bxxz)
    id = Matrix{ComplexF64}(I, 2, 2)
    h12, h23 = kron(h, id), kron(id, h)
    j = im * (h12 * h23 - h23 * h12)
    current = trans_inv_operator(j, 3, Bxxz)
    ops = [current, trans_inv_operator(spin("xx"), 2, Bxxz),
           trans_inv_operator(spin("zz"), 2, Bxxz), trans_inv_operator(spin("x"), 1, Bxxz)]
    xxz = conserved_operators(Hxxz, ops)
    @test norm(Matrix(current)) > 1
    @test norm(Matrix(Hxxz) * Matrix(current) - Matrix(current) * Matrix(Hxxz)) < 1e-12
    @test xxz.values ≈ [0, 0.045, 0.5, 1.245] atol=1e-11
    @test abs(dot(xxz.vectors[:, 1], xxz.overlap[:, 1])) / sqrt(real(xxz.overlap[1, 1])) ≈ 1

    # Recover the current from individual strings, without supplying the current.
    strings = ("xyz", "xzy", "yxz", "yzx", "zxy", "zyx")
    blind_ops = [trans_inv_operator(spin(s), 3, Bxxz) for s in strings]
    blind = conserved_operators(Hxxz, blind_ops)
    null_vectors = blind.vectors[:, findall(v -> abs(v) < 1e-11, blind.values)]
    overlaps = [real(dot(Matrix(o), Matrix(current))) / size(Hxxz, 1) for o in blind_ops]
    coeffs = null_vectors * (null_vectors' * overlaps)
    recovered = sum(coeffs[i] * Matrix(blind_ops[i]) for i in eachindex(blind_ops))
    @test norm(recovered - Matrix(current)) / norm(Matrix(current)) < 1e-10
end

@testset "Sparse conserved-operator support" begin
    d = 32
    H = spdiagm(0 => collect(1.0:d))
    P = sparse([1], [1], [1.0], d, d)
    X = sparse([1, 2], [2, 1], [1.0, 1.0], d, d)
    Y = sparse([1, 2], [2, 1], ComplexF64[-im, im], d, d)
    outside = sparse([d], [d], [1.0], d, d)

    # Zero rows and a zero commutator must retain the original diagnostics.
    dependent = conserved_operators(H, [P, 2P, 3P, zero(P)])
    @test dependent.rank == 1
    @test dependent.values == [0.0]
    @test dependent.singular_values ≈ [sqrt(3), 0, 0] atol=1e-12
    @test size(dependent.discarded) == (4, 3)
    @test norm(hcat(vec(P), vec(2P), vec(3P), vec(zero(P))) * dependent.discarded) < 1e-12
    @test conserved_operators(H, [P, zero(P)]; metric=:coefficients).values == [0.0, 0.0]

    # The imaginary component participates in real coefficient searches, and
    # the norm of an exclusion includes entries outside the candidates' support.
    candidates = [P, X, Y]
    excluded = conserved_operators(H, candidates; exclude=[Y])
    @test excluded.excluded_rank == 1
    @test excluded.values ≈ [0, 1] atol=1e-12
    @test conserved_operators(H, candidates; exclude=[Y + 1e12outside]).excluded_rank == 0

    up = sparse([1], [2], [1.0], d, d)
    down = copy(up')
    for matrices in ([up, down, P], [Matrix(up), down, P])
        result = conserved_operators(H, matrices; coefficients=:complex, exclude=[up + im * down])
        @test result.excluded_rank == 1
        @test result.values ≈ [0, 1] atol=1e-12
        @test result.vectors' * result.overlap * result.vectors ≈ I
        for (c, residual) in zip(eachcol(result.vectors), result.residuals)
            Q = sum(c .* matrices)
            @test abs(dot(up + im * down, Q)) < 1e-12
            @test residual ≈ norm(H * Q - Q * H) / sqrt(d) atol=1e-12
        end
    end

    # Two sparse stars have a commutator that fills the off-diagonal block.
    star = sparse(fill(1, d - 1), 2:d, ones(d - 1), d, d)
    weighted = star * H
    star_H = star + star'
    star_Q = weighted + weighted'
    fit = conserved_operators(star_H, [star_H, star_Q])
    dense = conserved_operators(Matrix(star_H), Matrix.([star_H, star_Q]))
    @test fit.values ≈ dense.values atol=1e-12
    @test fit.commutator ≈ dense.commutator
end

@testset "Projected operator-search roundoff" begin
    b = basis(L=12, N=6, k=1, threaded=false)
    H = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz")), 2, b)
    canceled = operator(spin("z"), [1], b)
    nonconserved = trans_inv_operator(spin("zz"), 2, b)
    fit = conserved_operators(H, [H, canceled, 1e-20 * nonconserved])
    reference = conserved_operators(H, [H, nonconserved])
    @test fit.rank == 2
    @test fit.values ≈ reference.values atol=1e-12
    @test iszero(fit.vectors[2, :])
    @test iszero(fit.overlap[2, 2])
    @test conserved_operators(H, [H, nonconserved]; exclude=[canceled]).excluded_rank == 0
    @test_throws ArgumentError conserved_operators(H, [canceled])
    @test_throws ArgumentError conserved_operators(H, [im * canceled])

    exchange = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy")), 2, b)
    id1 = operator(1e16 * spin("I"), [1], b)
    id2 = operator(1e16 * spin("I"), [2], b)
    shifted = conserved_operators(H, [id1 - id2 + exchange])
    @test shifted.rank == 1
    @test shifted.values ≈ conserved_operators(H, [exchange]).values

    flat = conserved_operators(H, [canceled]; metric=:coefficients)
    h, z = sparse(H), sparse(canceled)
    @test only(flat.residuals) ≈ norm(h * z - z * h) / sqrt(size(h, 1))

    d = 32
    Hm = spdiagm(0 => collect(1.0:d))
    anti = sparse([1], [2], [1e-30], d, d)
    anti = anti - anti'
    @test_throws ArgumentError conserved_operators(Hm, [anti])
    @test_throws ArgumentError conserved_operators(Hm, [anti + 1e16I])
    @test_throws ArgumentError conserved_operators(Hm, [anti + (1e16 + im) * I])
    @test_throws ArgumentError conserved_operators(Hm, [Matrix(anti + 1e16I)])
end

@testset "Shared operator-search optimization" begin
    X = [0.0 1; 1 0]
    Y = ComplexF64[0 -im; im 0]
    Z = [1.0 0; 0 -1]
    Id = Matrix{Float64}(I, 2, 2)

    # The coefficient metric retains even zero and linearly dependent operators.
    flat = conserved_operators(sqrt(5) * Z, [Z, 2Z, X, Y]; metric=:coefficients)
    @test flat.values ≈ [0, 0, 20, 20] atol=1e-12
    @test flat.rank == 4
    @test flat.overlap ≈ I
    @test flat.singular_values == ones(4)
    @test size(flat.discarded) == (4, 0)

    # Rank is determined after scaling individual physical operators.
    scaled = conserved_operators(Z, [1e6 * Z, X])
    @test scaled.values ≈ [0, 4] atol=1e-12
    @test scaled.rank == 2
    @test scaled.residuals .^ 2 ≈ scaled.values atol=1e-12
    @test scaled.vectors' * scaled.overlap * scaled.vectors ≈ I

    # Include zero and dependent directions, including more candidates than
    # the dimension of the complex operator space.
    redundant = conserved_operators(Z, [Z, 2Z, X, Y, Id, zeros(2, 2)]; coefficients=:complex)
    @test redundant.rank == 4
    @test size(redundant.discarded) == (6, 2)
    @test norm(hcat(vec(Z), vec(2Z), vec(X), vec(Y), vec(Id), zeros(4)) * redundant.discarded) < 1e-12

    # Exclusions use the projection of even an out-of-span operator.
    excluded = conserved_operators(Z, [Z, X]; exclude=[Z + Y])
    @test excluded.excluded_rank == 1
    @test excluded.values ≈ [4] atol=1e-12
    @test abs(dot(vec(Z + Y), vec(excluded.vectors[1, 1] * Z + excluded.vectors[2, 1] * X))) < 1e-12
    @test conserved_operators(Z, [Z, X]; exclude=[Y]).excluded_rank == 0
    @test_throws ArgumentError conserved_operators(Z, [Z]; exclude=[Z])
    @test_throws ArgumentError conserved_operators(Z, [Z]; metric=:coefficients, exclude=[Z])

    # Different bases of equal dimension cannot safely be mixed.
    Ba = ProjectedBasis(L=2, f=d -> d[1] == 0, threaded=false)
    Bb = ProjectedBasis(L=2, f=d -> d[1] == 1, threaded=false)
    @test size(Ba) == size(Bb)
    @test_throws ArgumentError conserved_operators(operator(spin("z"), [1], Ba), [operator(spin("z"), [1], Bb)])
    Ba2 = ProjectedBasis(L=2, f=d -> d[1] == 0, threaded=false)
    @test conserved_operators(operator(spin("z"), [1], Ba), [operator(spin("z"), [1], Ba2)]).rank == 1

    # Each state is an eigenstate of Z, but the mixture has nonzero variance.
    states = [2.0 0; 0 3.0]
    each = eigenstate_operators([Z], states)
    mixture = eigenstate_operators([Z], states; objective=:mixture)
    @test each.values ≈ [0] atol=1e-12
    @test mixture.values ≈ [1] atol=1e-12
    @test Matrix(covmat([Z], Matrix{Float64}(I, 2, 2))) ≈ Matrix(mixture.covariance)
    @test eigenstate_operators([Z], states; objective=:mixture, weights=[1, 3]).values ≈ [0.75]
    @test_throws ArgumentError eigenstate_operators([Z], zeros(2))
    @test_throws ArgumentError eigenstate_operators([Z], states; weights=[0, 0])

    # A metric built from physical operators removes dependent directions.
    qim = eigenstate_operators([Id, Z, 2Z, X], states[:, 1]; metric=:operator, exclude=[Id])
    @test qim.rank == 3
    @test qim.excluded_rank == 1
    @test qim.values ≈ [0, 1] atol=1e-12
    @test qim.vectors' * qim.overlap * qim.vectors ≈ I
    @test qim.residuals .^ 2 ≈ qim.values atol=1e-12

    # A wide residual map has an exact null space beyond the thin SVD.
    wide = eigenstate_operators([Id, X, Y, Z], [1.0, 0]; coefficients=:complex)
    @test length(wide.values) == 4
    @test count(v -> v < 1e-12, wide.values) == 3
    @test wide.residuals .^ 2 ≈ wide.values atol=1e-12
end

@testset "Eigenstate search with EDKit operators" begin
    B = TensorBasis(L=3, base=2)
    z = operator(spin("z"), [1], B)
    x = operator(spin("x"), [1], B)
    psi = zeros(ComplexF64, size(B, 1))
    psi[1] = 2
    fit = eigenstate_operators([z, x], psi)
    @test fit.values ≈ [0, 0.25] atol=1e-12
    @test fit.residuals .^ 2 ≈ fit.values atol=1e-12
end

@testset "Operator-search numerical stability" begin
    X = [0.0 1; 1 0]
    Y = ComplexF64[0 -im; im 0]
    Z = [1.0 0; 0 -1]
    states = Matrix{Float64}(I, 2, 2)

    # A change of energy zero keeps the commutator and operator metric fixed.
    @test conserved_operators(X + 1e16I, [X + Z]).values ≈ [2.0]
    shifted = conserved_operators(Z, [X + 1e16I])
    @test only(shifted.commutator) ≈ 4.0
    @test only(shifted.overlap) ≈ 1e32
    @test only(shifted.values) ≈ 4e-32

    # Integer entries must be promoted before the products in a commutator.
    scale = 2^32
    @test conserved_operators(scale * Int.(Z), [scale * Int.(X)]).values ≈ [4 * Float64(scale)^2]
    energy = 2^60
    @test conserved_operators([energy 0; 0 energy+1], [Int.(X)]).values ≈ [1.0]

    # An exclusion can need a different representation from the candidates.
    @test conserved_operators(Z, [Y, X]; exclude=[X]).values ≈ [4.0]
    @test conserved_operators(Z, [X]; exclude=[Y]).excluded_rank == 0

    # Normalizing weights must preserve a mixture even when their sum overflows.
    @test eigenstate_operators([Z], states; objective=:mixture, weights=[1e308, 1e308]).values ≈ [1.0]
    low_precision_weights = [nextfloat(Float16(0)), floatmax(Float16)]
    ratio = Float64(low_precision_weights[1]) / low_precision_weights[2]
    @test eigenstate_operators([Z], states; objective=:mixture, weights=low_precision_weights).values ≈
          [4ratio / (1 + ratio)^2]

    psi = [0.6, 0.8]
    expected = 1 - abs2(dot(psi, X * psi))
    @test only(covmat([X + 1e16I], psi)) ≈ expected
    @test only(eigenstate_operators([X + 1e16I], psi).covariance) ≈ expected
    basis = TensorBasis(L=1, base=2)
    local_op = operator(X + 1e16I, [1], basis)
    @test only(covmat([local_op], psi)) ≈ expected
    @test only(covmat([Z + 1e8I], states)) ≈ 1.0
    @test only(covmat([Z], states .* [2.0 3.0])) ≈ 0.25
    @test only(covmat([Z + 1e8I], states .* sqrt.([0.5 1.5]))) ≈ 0.75

    # A small coefficient can make an order-one contribution to the operator.
    ops = [X, 2.0^40 * X + Z]
    fit = qimsolve(ops, states[:, 1])
    @test size(fit) == (2, 1)
    recovered = sum(vec(fit) .* ops)
    @test norm(recovered) > 0
    @test norm(recovered - recovered[1, 1] * Z) < 1e-12 * norm(recovered)
end
