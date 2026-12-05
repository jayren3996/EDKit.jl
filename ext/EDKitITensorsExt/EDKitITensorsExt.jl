module EDKitITensorsExt

using LinearAlgebra
using ITensors
using ITensors.SiteTypes: SiteTypes, @SiteType_str, @StateName_str, op

import EDKit: mat2op, op2mat, tebd4

include("OperatorConversion.jl")
include("PauliSites.jl")
include("TEBD4.jl")

end
