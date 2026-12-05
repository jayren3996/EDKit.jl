@testset "Conserved search refines near-zero orbit projections" begin
    exchange_term = spin((1.0, "xx"), (1.0, "yy"))
    amplitude = 1e-18
    for (L, k) in ((8, 0), (12, 1))
        b = basis(; L, N=L ÷ 2, k, threaded=false)
        canceled = operator(spin("z"), [1], b)
        exchange = trans_inv_operator(exchange_term, 2, b)
        zz = trans_inv_operator(spin("zz"), 2, b)
        H = exchange + zz
        for small in (exchange, zz, operator(exchange_term, [1, 2], b))
            # For the local exchange, put its diagonal and off-diagonal
            # pieces in the same local matrix.
            candidate = if length(small) == 1
                operator(spin("zI") + amplitude * exchange_term, [1, 2], b)
            else
                canceled + amplitude * small
            end
            reference = conserved_operators(H, [H, small])
            fit = conserved_operators(H, [H, candidate, canceled])
            @test fit.rank == 2
            @test iszero(fit.overlap[3, 3])
            @test fit.values ≈ reference.values atol=1e-12
            @test fit.overlap[2, 2] / amplitude^2 ≈ reference.overlap[2, 2]
            @test fit.commutator[2, 2] / amplitude^2 ≈ reference.commutator[2, 2]
            excluded = conserved_operators(H, [H, small]; exclude=[candidate])
            @test excluded.excluded_rank == 1
        end
    end

    # On a two-dimensional torus the orbit gives the same mean for every
    # site. Use non-integer field coefficients with varying binary scales.
    nx, ny = 4, 3
    L = nx * ny
    tx = [mod1(x + 1, nx) + nx * y for y in 0:ny-1 for x in 1:nx]
    ty = [x + nx * mod(y + 1, ny) for y in 0:ny-1 for x in 1:nx]
    b = basis(; L, N=L ÷ 2, symmetries=[(tx, 1), (ty, 1)], threaded=false)
    fields = operator([(i / 7) * 2.0^(i - 6) * spin("z") for i in 1:L], collect(1:L), b)
    zz = operator(fill(spin("zz"), L), [[i, tx[i]] for i in 1:L], b)
    H = operator(fill(exchange_term, L), [[i, tx[i]] for i in 1:L], b)
    fit = conserved_operators(H, [H, im * fields + amplitude * zz, fields]; coefficients=:complex)
    reference = conserved_operators(H, [H, zz]; coefficients=:complex)
    @test fit.rank == 2
    @test iszero(fit.overlap[3, 3])
    @test fit.values ≈ reference.values atol=1e-12
    @test fit.overlap[2, 2] / amplitude^2 ≈ reference.overlap[2, 2]

    # A physical transition can return to the same orbit representative.
    # Here the sector has one orbit and every projected contribution is diagonal.
    b = basis(L=4, N=3, k=0, threaded=false)
    zero_mean = operator(spin("z") - 0.25I, [1], b)
    hop = operator(exchange_term, [1, 2], b)
    fit = conserved_operators(hop, [zero_mean + amplitude * hop])
    @test fit.rank == 1
    @test only(fit.overlap) / amplitude^2 ≈ abs2(only(Matrix(hop)))

    # The physical diagonal and the projected hopping contribution can
    # cancel. Check for a live remainder stored on a different bond.
    offset = operator(-0.25 * spin("I"), [1], b)
    next_hop = operator(exchange_term, [2, 3], b)
    mixed = conserved_operators(hop, [offset + hop + amplitude * next_hop])
    @test mixed.rank == 1
    @test only(mixed.overlap) / amplitude^2 ≈ abs2(only(Matrix(next_hop)))

    # Adding the group action gives an identity in the k=0 sector.
    # Its cancellation with a local identity must survive the shift used
    # when constructing the commutator.
    b = basis(L=4, N=2, k=0, threaded=false)
    rotated = [((s >> 1) | ((s & 1) << 3)) + 1 for s in 0:15]
    translation = sparse(rotated, 1:16, ones(16))
    sector_identity = operator((translation + translation') / 2, 1:4, b)
    offset = operator(-spin("I"), [1], b)
    H = trans_inv_operator(exchange_term, 2, b)
    zz = trans_inv_operator(spin("zz"), 2, b)
    reference = conserved_operators(H, [zz])
    near_zero = offset + sector_identity + amplitude * zz
    fit = conserved_operators(H, [near_zero])
    @test only(reference.commutator) > 0
    @test only(fit.commutator) / amplitude^2 ≈ only(reference.commutator)
    @test fit.values ≈ reference.values
    hfit = conserved_operators(near_zero, [H])
    href = conserved_operators(amplitude * zz, [H])
    @test only(hfit.values) / amplitude^2 ≈ only(href.values) / amplitude^2

    # A nontransitive two-site translation averages over one sublattice.
    b = basis(L=8, N=4, a=2, k=1, threaded=false)
    z = operator(spin("z"), [1], b)
    fit = conserved_operators(z, [z])
    @test fit.rank == 1
    @test only(fit.overlap) ≈ norm(Matrix(z))^2 / size(z, 1)
end
