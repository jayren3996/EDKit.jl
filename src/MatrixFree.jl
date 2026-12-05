include("MatrixFree/Binary.jl")
include("MatrixFree/LocalBlocks.jl")
include("MatrixFree/Radix.jl")
include("MatrixFree/Sectors.jl")

export matrixfree

"""
    matrixfree(H::Operator)

Prepare a reusable action of a fixed local operator. The result supports
`A * x`, `A(x)`, and three- or five-argument `mul!`, including matrix
right-hand sides for `*` and `mul!`. `timeevolve(H, ψ, t)` automatically
performs this preparation when the evolution cache is created.

Local matrices and their site lists are captured at preparation. Prepare again
after changing either, and treat the underlying basis as read-only while using
the result. The plan stores local transitions and, for supported reduced bases,
basis-index information. It never assembles the many-body Hamiltonian.
"""
function matrixfree(H::Operator)
    source, target = _operator_bases(H.B)
    plan = _prepare_full_tensor(H, source, target)
    isnothing(plan) && (plan = _prepare_binary_product(H, source, target))
    isnothing(plan) && (plan = _prepare_radix_product(H, source, target))
    isnothing(plan) && (plan = _prepare_sector(H, source, target))
    if isnothing(plan)
        # Preserve generic projection for custom bases and large index spaces.
        plan = Operator(deepcopy(H.M), deepcopy(H.I), H.B)
    end
    MatrixFreeOperator{eltype(H),typeof(plan)}(size(H), plan)
end
matrixfree(A::MatrixFreeOperator) = A
_add_matrixfree!(y, H::Operator, x, α) = _add_action!(y, H, x, α)
