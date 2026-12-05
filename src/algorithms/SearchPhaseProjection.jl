# Only pure spin rotations have both the exact character and the simple
# orbit action used here. Legacy translation has exact ±1 tables at its
# real momenta, but stores only rounded phases at other momenta.
_search_phase_character(::AbstractBasis) = nothing
function _search_phase_character(b::AbelianBasis)
    step = _pure_rotation(b.G)
    step < 0 && return nothing
    (step, only(b.G.phase_steps), b.G.phase_denominator)
end
function _search_phase_character(b::TranslationalBasis)
    all(isone, b.C) && return (b.A, 0, 1)
    all(i -> b.C[i] == (isodd(i) ? 1 : -1), eachindex(b.C)) && return (b.A, 1, 2)
    nothing
end

# Divide by a monic polynomial in place. Generation needs the quotient,
# while projection uses the remainder.
function _search_polynomial_divide!(p, divisor, quotient=nothing)
    degree = length(divisor) - 1
    for i in length(p):-1:degree+1
        coefficient = p[i]
        !isnothing(quotient) && (quotient[i - degree] = coefficient)
        iszero(coefficient) && continue
        for j in eachindex(divisor)
            p[i - degree + j - 1] -= coefficient * divisor[j]
        end
    end
    resize!(p, degree)
end

function _search_cyclotomic(n, cache=Dict{Int,Vector{BigInt}}())
    get!(cache, n) do
        p = zeros(BigInt, n + 1)
        p[1], p[end] = -1, 1
        for d in 1:n÷2
            iszero(n % d) || continue
            divisor = _search_cyclotomic(d, cache)
            quotient = Vector{BigInt}(undef, length(p) - length(divisor) + 1)
            _search_polynomial_divide!(p, divisor, quotient)
            p = quotient
        end
        p
    end
end

function _search_phase_supported(o::Operator)
    T = _term_eltype(o)
    !_has_jw_parity(o) &&
        T <: Union{_SearchExactReal,Complex{<:_SearchExactReal}} &&
        real(eltype(o)) <: Union{Float16,Float32,Float64} &&
        !isnothing(_search_phase_character(o.B)) && order(o.B) <= 64 &&
        all(m -> all(isfinite, nonzeros(m)), o.M)
end

function _search_phase_refinement(o::Operator, fallback=nothing)
    if !_search_phase_supported(o)
        return isnothing(fallback) ? sparse(o) : fallback
    end
    _search_phase_projection(o, _search_phase_character(o.B))
end

function _search_phase_projection(o, (step, numerator, denominator))
    b = o.B
    d = size(b, 1)
    T = eltype(o)
    rows, cols, values = Int[], Int[], T[]
    sums, mass, count = zeros(T, d), zeros(real(T), d), zeros(Int, d)
    touched = Int[]
    Q = Rational{BigInt}
    ambiguous = Dict{Int,Vector{Q}}()
    divisor = nothing
    root_order = lcm(denominator, T <: Real ? 1 : 4)
    workspace = _operator_workspace(o, b, b)
    orbit, target = similar(b.dgt), similar(b.dgt)
    q = order(b)

    for j in 1:d
        _foreach_operator_column(o, b, b, j, workspace) do i, z
            count[i] == 0 && push!(touched, i)
            sums[i] += z
            mass[i] += abs(z)
            count[i] += 1
        end
        for i in touched
            # The trigger includes phase, normalization and accumulation
            # roundoff. It only selects coordinates for exact recomputation.
            if isfinite(mass[i]) && abs(sums[i]) <= (64eps(real(T)) * (q + count[i])) * mass[i]
                ambiguous[i] = zeros(Q, root_order)
            end
        end
        if !isempty(ambiguous)
            isnothing(divisor) && (divisor = _search_cyclotomic(root_order))
            period = _search_phase_numerators!(ambiguous, o, j, orbit, target, step,
                                               numerator * (root_order ÷ denominator), root_order)
            for (i, polynomial) in ambiguous
                _search_polynomial_divide!(polynomial, divisor)
                if all(iszero, polynomial)
                    sums[i] = zero(T)
                else
                    target_period = _search_translation_period(b, i, step, target)
                    value = _search_evaluate_phase(T, polynomial, root_order, period * target_period)
                    if isnothing(value)
                        # The remainder proves a nonzero value and the original
                        # floating-point entry is too uncertain to substitute.
                        message = "Could not accurately evaluate the nonzero projected entry ($i, $j)."
                        @static if VERSION >= v"1.12"
                            error(message * " Adaptive precision reached 4096 bits. Supply an accurately projected matrix.")
                        else
                            error(message * " Increase the caller's BigFloat precision with setprecision and retry.")
                        end
                    end
                    sums[i] = value
                end
            end
            empty!(ambiguous)
        end
        for i in touched
            if !iszero(sums[i])
                push!(rows, i)
                push!(cols, j)
                push!(values, sums[i])
            end
            sums[i], mass[i], count[i] = zero(T), zero(real(T)), 0
        end
        empty!(touched)
    end
    sparse(rows, cols, values, d, d)
end

function _search_phase_numerators!(polynomials, o, j, source, target, step, phase_step, m)
    b = o.B
    L, q = length(b), order(b)
    initial = content(b, j)
    change!(b, j, source)
    for s in 0:q-1
        copyto!(target, source)
        _foreach_local_transition(o, target, b.B) do value
            iszero(value) && return
            rep, t = _translation_canonical(index(target; base=b.B), L, step, b.B, q)
            i = binary_search(b.I, rep)
            p = get(polynomials, i, nothing)
            isnothing(p) && return
            # The source phase for s shifts and the bra phase for t shifts
            # back to its representative multiply to the phase for s + t.
            k = mod((s + t) * phase_step, m)
            p[k+1] += Rational{BigInt}(real(value))
            iszero(imag(value)) || (p[mod(k + m ÷ 4, m)+1] += Rational{BigInt}(imag(value)))
        end
        circshift!(source, step)
        index(source; base=b.B) == initial && return s + 1
    end
    q
end

function _search_translation_period(b, i, step, dgt)
    initial = content(b, i)
    change!(b, i, dgt)
    for period in 1:order(b)-1
        circshift!(dgt, step)
        index(dgt; base=b.B) == initial && return period
    end
    order(b)
end

function _search_evaluate_phase_once(::Type{T}, coefficients, m, normalization) where T
    total = zero(Complex{BigFloat})
    mass = zero(BigFloat)
    for (i, coefficient) in enumerate(coefficients)
        iszero(coefficient) && continue
        c = BigFloat(coefficient)
        total += c * cispi(BigFloat(2(i - 1)) / m)
        mass += abs(c)
    end
    # A nonzero polynomial remainder needs numerical evaluation. Keep
    # increasing precision if evaluation cancels enough to lose accuracy.
    # Exact zero coordinates were already resolved by polynomial division.
    error_scale = 32 * length(coefficients) * eps(BigFloat) * mass
    divisor = sqrt(BigFloat(normalization))
    magnitude = abs(total)
    underflow = BigFloat(nextfloat(zero(real(T)))) * divisor / 2
    if magnitude * eps(real(T)) <= error_scale && magnitude + error_scale >= underflow
        return nothing
    end
    value = total / divisor
    T <: Real ? T(real(value)) : T(value)
end

function _search_evaluate_phase(::Type{T}, coefficients, m, normalization) where T
    @static if VERSION >= v"1.12"
        for bits in (128, 256, 512, 1024, 2048, 4096)
            value = setprecision(BigFloat, bits) do
                _search_evaluate_phase_once(T, coefficients, m, normalization)
            end
            isnothing(value) || return value
        end
        nothing
    else
        # Earlier Julia versions apply setprecision globally. Use the
        # caller's current precision and report any unresolved remainder.
        _search_evaluate_phase_once(T, coefficients, m, normalization)
    end
end
