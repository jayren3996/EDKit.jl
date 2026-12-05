# Architecture

`EDKit` is a single Julia module with several internal subsystems that work together.

The important thing for users is not the file layout, but the workflow boundary between these subsystems.

For contributors and AI agents, the file layout is still important as a
navigation tool, so this page also points back to the implementation layers
where each concept lives.

## Mental Model

A typical EDKit workflow looks like this:

1. choose a basis,
2. build a many-body operator from local terms,
3. act on vectors or convert to explicit matrices,
4. optionally move between bases or compute diagnostics,
5. optionally switch into tensor-network or Lindblad-specific tooling.

The package is designed so that the basis and the operator representation stay separate. You do not hard-code a Hamiltonian as one huge matrix first and then try to add symmetry later. Instead, the basis decides how local actions are embedded into the state space.

## Main Subsystems

### Bases

Basis objects describe the state space in which operators act.

EDKit includes:

- `TensorBasis` for the full tensor-product Hilbert space,
- `ProjectedBasis` for constrained or fixed-charge subspaces,
- translational, parity, flip, and combined symmetry bases,
- `basis(...)` as the high-level constructor for common symmetry combinations.

These are covered in [Bases and Sectors](bases.md).

Implementation files:

- `src/Basis/AbstractBasis.jl`
- `src/Basis/ProjectedBasis.jl`
- `src/Basis/TranslationalBasis.jl`
- `src/Basis/ParityBasis.jl`
- `src/Basis/FlipBasis.jl`
- `src/Basis/ParityFlipBasis.jl`
- `src/Basis/TranslationalParityBasis.jl`
- `src/Basis/TranslationalFlipBasis.jl`
- `src/Basis/AbelianBasis.jl`

### Operators

The `Operator` abstraction stores a many-body operator as local matrices plus the sites they act on, together with a basis object. This lets one operator description serve several numerical roles.

These are covered in [Operators](operators.md).

Implementation files:

- `src/Operator.jl`

### Maps

`DoubleBasis` and `symmetrizer` let you build linear maps between related bases, especially between full-space and symmetry-reduced descriptions.

These are covered in [Maps and Symmetrizers](maps.md).

Implementation files:

- `src/LinearMap.jl`

### Entanglement

The Schmidt and entropy tools work on both full and symmetry-aware bases. They provide a practical bridge between state vectors and bipartite diagnostics.

These are covered in [Entanglement](entanglement.md).

Implementation files:

- `src/Schmidt.jl`

### ITensor Tools

EDKit also ships utilities for moving between vectors, operators, MPS, MPO, and Pauli-space representations. These are not the entry point for most users, but they become valuable once exact-diagonalization and tensor-network workflows need to meet.

These are covered in [ITensor Workflows](itensors.md).

Implementation files:

- `src/ITensors/PauliBasis.jl` for the matrix-based Pauli algebra
- `ext/EDKitITensorsExt/` for operator conversion, Pauli sites, and gate construction
- `ext/EDKitITensorMPSExt/` for MPS/MPO conversion, diagnostics, and TEBD sweeps

### Lindblad And Quadratic Solvers

The package includes both many-body Lindblad evolution and quadratic-fermion covariance-matrix workflows. They solve related physical problems with different scaling and assumptions.

These are covered in [Lindblad Workflows](lindblad.md).

Implementation files:

- `src/algorithms/Lindblad.jl`
- `src/algorithms/QIM.jl`

### Closed-System Time Evolution

The adaptive Krylov/Lanczos propagator evolves state vectors under Hermitian
`Operator`s without materializing the Hamiltonian. It anchors a Lanczos basis
at a state and reuses it as a reduced dynamical model across as many requested
output times as a defect monitor allows, restarting or extending the basis
only when needed.

This layer is covered in [Time Evolution](time-evolution.md).

Implementation files:

- `src/algorithms/TimeEvolution.jl`

## Threading Model

EDKit's matrix-free operator application mutates a digit buffer (`dgt`) on every basis state it visits. To avoid data races when multiple threads share the same operator, EDKit uses **explicit buffer passing**: each thread allocates a small thread-local `Vector{Int}` of length `L` and passes it through `change!`, `index`, and `colmn!`. No locks or atomics are needed; thread safety comes from the absence of shared mutable state.

This pattern applies to:

- `mul(H, v)` and `mul(H, M)` (threaded operator application),
- `H * v` and `mul!(target, H, v)` (single-threaded, uses a local buffer),
- `addto!`, `Array(H)`, `sparse(H)` (matrix construction),
- `schmidt` and `ent_S` (entanglement diagnostics),
- `basis_embedding` and `DoubleBasis` maps.

The `b.dgt` field in basis structs is retained for backward compatibility but is no longer mutated by any internal hot path.

## How The Pieces Fit

The architecture is easiest to understand through examples:

- use `basis(...)` or a concrete basis type to define the state space,
- use `operator` or `trans_inv_operator` to construct the model,
- use `H * psi`, `mul(H, psi)`, `Array(H)`, or `sparse(H)` depending on the calculation,
- use `timeevolve(H, ψ0, t)` for closed-system real-time dynamics when you
  want matrix-free propagation,
- use `DoubleBasis` when you need overlap or projection maps between bases,
- use `ent_S` or `schmidt` when you need bipartite diagnostics,
- move into ITensor or Lindblad workflows only when the problem demands them.

This separation keeps model specification stable while the representation choice changes with the numerical task.
