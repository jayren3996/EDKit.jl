"""
    EDKit

Julia package for exact diagonalization, symmetry-resolved basis construction,
many-body operator assembly, entanglement diagnostics, selected ITensor
conversions, and open-system or quadratic-fermion workflows.

The package is organized around a small number of central abstractions:
- basis objects describe state spaces and symmetry sectors,
- [`Operator`](@ref) stores many-body operators as sums of local terms,
- conversion helpers move between vectors, matrices, MPS/MPO objects, and
  symmetry-adapted coordinates.

Public names are available through this top-level module. Tensor-network
methods load through package extensions with ITensors and ITensorMPS.
"""
module EDKit

using LinearAlgebra, SparseArrays, Random, Combinatorics
using LRUCache
using KrylovKit: eigsolve

import Base: +, -, *, /, Array, Vector, Matrix, size, length, eltype, digits, copy
import LinearAlgebra: norm, mul!

include("Basis/AbstractBasis.jl")
include("Basis/MixedTensorBasis.jl")
include("Basis/ProjectedBasis.jl")
include("Basis/TranslationalBasis.jl")
include("Basis/TranslationalFermionBasis.jl")
include("Basis/TranslationalParityBasis.jl")
include("Basis/TranslationalFlipBasis.jl")
include("Basis/ParityBasis.jl")
include("Basis/FlipBasis.jl")
include("Basis/ParityFlipBasis.jl")
include("Basis/AbelianBasis.jl")
include("Basis/SpinlessFermionBasis.jl")
include("Basis/SpinfulFermionBasis.jl")


include("LinearMap.jl")
include("Schmidt.jl")
include("Operator.jl")
include("FermionOperator.jl")
include("MatrixFree.jl")
include("ToolKit.jl")

include("algorithms/ConservedOperators.jl")
include("algorithms/SearchOrbitProjection.jl")
include("algorithms/SearchPhaseProjection.jl")
include("algorithms/Lindblad.jl")
include("algorithms/LindbladEvolution.jl")
include("algorithms/QIM.jl")
include("algorithms/TimeEvolution.jl")

include("ITensors/Interface.jl")
include("ITensors/ITensorsKit.jl")
include("ITensors/PauliBasis.jl")

end # module
