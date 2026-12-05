module EDKitITensorMPSExt

using LinearAlgebra
using ITensors, ITensorMPS
using LRUCache: LRU

using EDKit: AbstractBasis, ParityBasis, PAULI, change!, entropy, index, order, pauli_list,
             vec2tensor
import EDKit: density_expect, density_norm, ent_S, ent_S!, ent_specs, ent_specs!, mps2pmps,
              mps2vec, mpo2pmpo, pbcmps, pmps2mpo, productstate, tebd_n!, vec2mps

include("MPSKit.jl")
include("PauliNetworks.jl")
include("TEBD.jl")

end
