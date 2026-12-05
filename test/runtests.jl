using EDKit
using ITensors
using ITensorMPS
using LinearAlgebra
using Random
using SparseArrays
using Test

include("TestHelpers.jl")
include("core_tests.jl")
include("basis_tests.jl")
include("entanglement_tests.jl")
include("entanglement_routing_tests.jl")
include("advanced_tests.jl")
include("lindblad_tests.jl")
include("covariance_numeric_tests.jl")
include("lindblad_shift_tests.jl")
include("itensor_tests.jl")
include("abelian_overhaul_tests.jl")
include("matrixfree_product_tests.jl")
include("matrixfree_radix_tests.jl")
include("matrixfree_sector_tests.jl")
include("timeevolve_tests.jl")
include("lindblad_timeevolve_tests.jl")
include("fermion_tests.jl")
include("analytic_physics_tests.jl")
include("remediation_tests.jl")
include("extension_tests.jl")

include("conserved_operator_tests.jl")
include("conserved_projection_tests.jl")
include("search_phase_projection_tests.jl")
include("search_exclusion_tests.jl")
