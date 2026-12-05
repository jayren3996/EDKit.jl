#----------------------------------------------------------------------------------------------------
# TEBD4
#----------------------------------------------------------------------------------------------------
"""
    TrotterSweep

Internal descriptor for one sub-sweep in a Suzuki-Trotter decomposition.
"""
struct TrotterSweep
    τ::Float64
    step::Int64
    offset::Int64
end
#----------------------------------------------------------------------------------------------------
const Order4 = begin # Bartel & Zhang, Annals of Physics 418, 168165 (2020) Eq. 32
    τ2 = 1/(4-4^(1/3))
    τ2b = 1/(4-4^(1/3))/2
    τ3 = (1-4/(4-4^(1/3)))
    τ4 = (1-3/(4-4^(1/3)))/2
    TS = TrotterSweep
    [
        TS(τ2b, 2, 1),
        TS(τ2, -2, 0),
        TS(τ2,  2, 1),
        TS(τ2, -2, 0),
        TS(τ4,  2, 1),
        TS(τ3, -2, 0),
        TS(τ4,  2, 1),
        TS(τ2, -2, 0),
        TS(τ2,  2, 1),
        TS(τ2, -2, 0),
        TS(τ2b, 2, 1)
    ]
end
#----------------------------------------------------------------------------------------------------
const Order4n3 = begin # Bartel & Zhang, Annals of Physics 418, 168165 (2020) Eq. 53
    u = BigFloat("0.095968145884398107402")
    q1 = BigFloat("0.43046123580897338276")
    r1 = BigFloat("-0.075403897922216340661")
    q2 = BigFloat("-0.12443549678124729963")
    r2 = BigFloat("0.5") - (u + r1)
    u1 = u
    v1 = q1 - u1
    u2 = r1 - v1
    v2 = q2 - u2
    u3 = r2 - v2 # = 1/2 -q2 - q1

    TS = TrotterSweep
    [
        TS(u,    3, 0),
        TS(u,   -3, 1),
        TS(q1  , 3, 2),
        TS(v1  ,-3, 1),
        TS(r1  , 3, 0),
        TS(u2  ,-3, 1),
        TS(q2  , 3, 2),
        TS(v2  ,-3, 1),
        TS(r2  , 3, 0),
        TS(u3  ,-3, 1),
        TS(2*u3, 3, 2),
        TS(u3  ,-3, 1),
        TS(r2  , 3, 0),
        TS(v2  ,-3, 1),
        TS(q2  , 3, 2),
        TS(u2  ,-3, 1),
        TS(r1  , 3, 0),
        TS(v1  ,-3, 1),
        TS(q1  , 3, 2),
        TS(u,   -3, 1),
        TS(u,    3, 0)
    ]
end
#----------------------------------------------------------------------------------------------------
"""
    tebd4(h, s, τ)

Construct a fourth-order Trotter gate sequence for local Hamiltonian terms `h`
acting on the ITensor site indices `s`.

The output is a vector of ITensor gates that can be applied in order to perform
one fourth-order TEBD time step of size `τ`.

Arguments:
- `h`: local Hamiltonian matrices placed along the chain.
- `s`: ITensor site indices.
- `τ`: time-step multiplier. The gate built is `exp(τ·h)`, so `τ` multiplies the
  local Hamiltonian directly. For **real-time** evolution by `dt`, pass
  `τ = -im*dt`; passing a real `dt` performs imaginary-time evolution.

Returns:
- A vector of gate ITensors ordered according to the fourth-order decomposition.
"""
function tebd4(
    h::Vector{<:AbstractMatrix},
    s::Vector{<:Index},
    τ::Number
)
    n = round(Int64, log(space(s[1]), size(h[1],1)) )
    SW = if n == 2
        Order4
    elseif n == 3
        Order4n3
    else
        error("n should be 2 or 3, instead got $n.")
    end

    N = length(s)
    gates = ITensor[]
    for sweep in SW
        step = abs(sweep.step)
        ran = (1+sweep.offset):step:N-step+1
        ran = sweep.step < 0 ? reverse(ran) : ran

        for l in ran
            U = exp(h[l] * sweep.τ * τ)
            G = mat2op(U, s[l:l+step-1]...)
            push!(gates, G)
        end
    end
    gates
end
