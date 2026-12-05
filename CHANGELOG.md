# Changelog

All notable changes to EDKit.jl are recorded here, following
[Keep a Changelog](https://keepachangelog.com/) and (loosely) SemVer.

## [Unreleased] — targeting 0.6.0

This release is the outcome of a full section-by-section review. It includes
breaking changes; see each entry below.

### Breaking
- Dense `steadystate` reports numerically degenerate stationary spaces as an
  error. Diagnostics for a returned state include its smallest eigenvalue.
- `qimsolve` returns orthonormal coefficient columns, preserving small
  coefficients that contribute to the reconstructed operator.
- The one-dimensional `basis(k=…)` and `TranslationalBasis(k=…)` use the
  same physical right-shift eigenvalue, `exp(-2πim*k/(L/a))`. To reproduce a
  block labeled `k` by the previous high-level constructor, use `-k` modulo
  `L/a`. The zero and zone-boundary momenta retain their labels.
- Three-argument `mul!(y, H, x)` overwrites `y`. Use
  `mul!(y, H, x, 1, 1)` where a previous result should accumulate.
- The tensor-network bridges load through package extensions. Add ITensors
  and ITensorMPS to environments using MPS workflows, then load both
  packages alongside EDKit.
- `basis(...)` with a fixed charge `N` and a spin-inversion symmetry (`z` or a
  custom inversion generator) off half-filling now throws instead of silently
  returning an incomplete basis with a wrong spectrum (`abelian-1`).
- `productstate(v, B)` returns a normalized sector state. Use
  `productstate(v, B; normalize=false)` for the raw orthogonal projection
  and its physical sector weight.
- Basis constructors (`TensorBasis`, `ProjectedBasis`, `AbelianBasis`, and the
  symmetry bases) now error when `base^L` does not fit the chosen index `dtype`,
  instead of silently overflowing to wrong/negative/empty representatives
  (`bug-1`, `bug-2`, `bug-3`).
- `order(b)` for the translational bases now returns the orbit size `L/a` (and
  `2L/a` for the parity/flip variants) instead of `L`/`2L`. This corrects
  `symmetrizer`/`basis_embedding`/`mps2vec` normalization for unit cells `a>1`
  (results were off by a factor of `a`); `a=1` is unaffected (`trans-1`).
- `ParityBasis`/`FlipBasis`/`ParityFlipBasis` now re-check a custom predicate `f`
  on each symmetry-orbit partner (reflection/flip), rejecting orbits that are not
  `f`-closed. A non-symmetry-invariant `f` previously produced an over-counted,
  invalid basis; it now yields the correct (smaller, possibly empty) basis
  (`parityflip-2`).

### Fixed
- Near-zero projected search directions can be rebuilt using orbit means
  and, for supported pure translations, exact character cancellation.
  The two operator searches use the full exclusion norm for their rank test.
- Many-body Lindblad evolution preserves represented gaps in the presence of
  large real energy offsets. Covariance construction handles unsigned occupations
  and promotes fixed-width integer jumps before multiplication.
- The dedicated spin-flip bases use the requested index width for the complement
  label. Serial basis enumeration preserves narrow index types, and
  unfiltered `ProjectedBasis(L=...)` returns the full product-state list.
- `timeevolve` prepares the matrix-free action of a local Hamiltonian once per
  evolution. `matrixfree(H)` exposes the same action for repeated products and
  other iterative solvers.
- Abelian sectors use exact integer characters to check stabilizers, including
  relations among redundant generators. Unsigned indices now give the same
  higher-spin fixed-charge sectors as signed indices.
- Finite-lattice operators that preserve a sector's site permutations can use
  one orbit representative for both assembly and matrix-free application.
- Fermion operators store parity strings compactly. Periodic Hubbard hopping
  and single creation operators keep their signs when applied across sectors.
- Dilute occupation sectors use the occupied subsystem configurations for
  Schmidt spectra. Rényi entropies are stable near one and at infinite order.
- Pauli-space MPO sandwich maps support complex bond gauges. Full-chain TEBD
  gates apply in sweep order, and MPS conversion preserves complex amplitudes.
- Quadratic Lindblad generators use the Hermitian hopping and antisymmetric
  pairing components. Lindblad maps snapshot the supplied jumps and Hamiltonian.
- Conserved-operator and covariance searches handle common scalar offsets,
  overflow-prone integer products, and large finite mixture weights.
- Local observables and rectangular operators use the physical source and
  target projections. Taking the adjoint exchanges the two coordinate spaces.
  Subsystem charge projections now retain the Schmidt amplitude and phase.
- Lanczos and Lindblad propagation retain the boundary residual and resolve
  the time interval used for error estimation, including in weakly coupled
  systems. Steady-state calculations can return a residual and convergence flag.
- Fixed-charge enumeration uses the basis index type. Spinful sectors with
  per-species counts can be constructed directly from the allowed occupations.
- `mul!(target, opt::Operator, m::AbstractMatrix, …)` now uses the `sparse!`
  cache (SpMM) like `*` and `mul` already did, so block and iterative-solver code
  that calls the standard `mul!` gets the documented acceleration instead of
  silently falling back to the matrix-free path (`operator-2`, `operator-5`).
- Documented `sparse!`'s snapshot semantics: the cache is keyed by object
  identity, so mutating an operator's stored matrices in place after `sparse!`
  requires a fresh `sparse!` call to refresh the cache (`operator-1`).
- The public 2-arg `index(B::AbelianBasis, dgt)` no longer mutates the basis's
  shared group odometer `B.G`, making it (and `index_nocheck`) thread-safe like
  the internal hot paths (`abelian-3`).
- Added `copy` methods for `ParityBasis`, `FlipBasis`, and `ParityFlipBasis`
  (previously a `MethodError`), matching the other bases (`parityflip-4`).
- Documented that `covmat` computes the anticommutator covariance only for
  **Hermitian** operators (`qim-1`).
- Documented `tebd4`'s `exp(τ·h)` convention: real-time evolution by `dt` needs
  `τ = -im*dt`; a real `dt` performs imaginary-time evolution (`tebd4`).
- `change!(dgt, ind; base)` accepts `ind`/`base` integer types that differ from
  the digit buffer's element type (e.g. an `Int64` index into an `Int32` buffer),
  converting internally instead of throwing a `MethodError` (`bug-4`).
- `entropy(s; α, cutoff)` now forwards `cutoff` to the Rényi branch (α∉{0,1}) and
  `renyi_entropy` normalizes its input over above-cutoff entries, so noise
  Schmidt values are dropped and unnormalized inputs give correct entropies
  (`schmidt-1`, `schmidt-2`).
- `expm`/`expv` now use scaling-and-squaring, so they stay accurate for matrices
  with large norm (the previous fixed-order Taylor truncation diverged for
  `‖A‖ ≳ 5`) (`expm-1`).
- `gapratio`/`meangapratio` gained a `sorted` keyword (sorts the spectrum when
  `false`) and now return `NaN` for fully-degenerate `0/0` gaps instead of a
  spurious `1.0`; `meangapratio` filters those out (`gapratio-1`).
- The adaptive Krylov time-evolution defect monitor now **shrinks the candidate
  interval** instead of under-sampling it when full Nyquist resolution would
  exceed the sample cap. Previously a very large `ω·τ` could leave a long
  interval sampled below the Nyquist rate, letting the integrated defect
  `∫η` (which bounds the error) exceed `tol` between samples; the monitor is now
  always fully resolved on every accepted interval (`te-1`).

### Performance
- Binary projected-basis Schmidt spectra choose direct or compact charge blocks
  from the cut size and the occupied sector, including dilute asymmetric cuts.
- Entanglement spectra and entropies can factor Schmidt matrices into
  subsystem charge blocks when the state has a single total occupation.
- Conserved-operator searches can restrict the residual and metric matrices
  to their nonzero coordinates while retaining their SVD-based solver.
- Dense unions of fermion-number sectors can enumerate all sectors in one
  pass. Translated fermion terms are assembled in one batch.
- Binary reflection and fixed-charge enumeration use bit operations. Sparse
  basis embeddings write sorted orbit columns directly, with scratch space
  independent of the number of full-space rows.
- Contiguous Schmidt cuts use encoded orbit coordinates. Mixed tensor-product
  states also support the reshape/permutation path for ordered or scattered cuts.
- Mean adjacent-gap statistics stream over the spectrum without allocating
  intermediate spacing or ratio vectors for sorted input.
- `ParityBasis`, `FlipBasis`, `ParityFlipBasis` now have a real (`Float64`)
  element type, making their `index` type-stable and letting real Hamiltonians
  assemble as real matrices instead of `ComplexF64` (`parityflip-1`).
- `AbelianBasis` now reports a real (`Float64`) element type for real-character
  sectors (k=0, parity, spin-flip, and k=L/2), keyed on its phase-table type
  parameter, so the most common symmetry workflows assemble and diagonalize real
  matrices at half the memory/FLOPs; genuine momentum sectors remain
  `ComplexF64` (`abelian-5`).
- `operator(...)` deduplicates repeated local-term supports in `O(num)` via a
  `Dict` instead of an `O(num²)` linear scan, speeding up construction of
  operators with many terms (`operator-6`).
- Fixed-charge construction for `base>2` (`ProjectedBasis`/`TranslationalBasis`
  with `N`) now enumerates only in-range digit strings via a bounded mixed-radix
  generator, instead of generating all compositions and discarding 70–95% of
  them — markedly faster for large qudit bases (`optimization-1`).
- `basis_embedding` (and therefore `symmetrizer`) now builds a **sparse** matrix
  with the basis's natural element type instead of a dense `base^L × dim`
  `ComplexF64` matrix, so these maps scale to larger systems and real sectors
  stay real (`linearmap-1`).

### Added
- `MixedTensorBasis(dims=[…])` — full tensor-product basis with **per-site local
  dimensions** (e.g. alternating spin-½/spin-1 chains, spin-boson models, bosons
  with per-site cutoffs). Operators (`operator(mat, sites, B)`) and entanglement
  (`schmidt`/`rdm`/`ent_S`/`mutual_information`) work via mixed-radix
  `index`/`change!`. The scalar `TensorBasis` and its base-2 fast kernel are
  untouched; the mixed-radix branch is folded away at compile time on the scalar
  path (`extension-1`).
- `TranslationalFermionBasis(L=…, N=…, k=…)` — momentum-resolved basis for
  spinless fermions at fixed `N`. The many-body translation sign
  `(−1)^((N−1)·n_wrap)` (periodic for odd `N`, antiperiodic for even `N`) is
  baked into the orbit phase, so `trans_inv_fermion_operator` builds correct
  Hamiltonians per momentum sector. Verified: the union of all `k`-sector spectra
  equals the full `N`-sector spectrum. Real (`Float64`) for `k=0` and `k=L/2`
  sectors. The Jordan-Wigner guard is relaxed for this one basis type (`e2`).
- `SpinfulFermionBasis(L=…, S=2, N=…)` — spinful / multi-species fermion
  occupation basis over `M = S·L` modes (blocked ordering `mode(i,σ)=(σ−1)L+i`),
  with per-species `(N₁,…,N_S)` or total-`N` sectors. Spin-aware operators via
  `fermion_operator(op, [(site, spin)…], B)` (spin `:↑`/`:↓` or integer species)
  and a `fermionmode(B, site, spin)` helper. A `hubbard(B; t, U, μ, boundary)`
  helper builds the spin-½ Fermi–Hubbard Hamiltonian (`e1`).
- `timeevolve`/`timeevolve!` now support **backward and two-sided** evolution: a
  negative time evolves by `exp(+i|t|H)`, and a forward pass followed by a
  backward pass enables OTOC / Heisenberg-picture workflows. Each cache evolves
  in one direction (fixed by its first motion); mixing positive and negative
  times in one stateless call is rejected (`te-4`).
- `steadystate(A)` computes a Lindblad steady state `ρ_ss` (`𝓛[ρ_ss]=0`) from a
  `LiouvillianMap`, `Lindblad`, or `(H, jumps)`. Uses dense diagonalization for
  small systems (`d ≤ 16`) and matrix-free Arnoldi (`KrylovKit.eigsolve`) for
  large ones, returning a trace-normalized Hermitian `DensityMatrix`
  (`lindblad-6`). This adds **KrylovKit** as a direct dependency (previously
  transitive via ITensorMPS).
- `rdm(v, Ainds, b)` returns the reduced density matrix `ρ_A = S S†` of a
  subsystem from a state vector, reusing every existing `schmidt` dispatch
  (works for tensor, projected, translational, parity/flip, and Abelian bases);
  real-phase bases give a real `ρ_A` (`schmidt-4`).
- `mutual_information(v, Ainds, Cinds, b)` computes `I(A:C) = S(A)+S(C)−S(A∪C)`
  between two disjoint subsystems, with `α`/`cutoff` forwarded to `ent_S`
  (`schmidt-4`).
- Continuous-integration workflow running the test suite on Julia 1.10 and
  latest across Ubuntu and macOS.

### Changed
- Relaxed the `ITensorMPS` compatibility bound from `^0.3` to `0.3, 0.4` so
  downstream environments can upgrade to ITensorMPS 0.4.x. Verified against
  ITensorMPS v0.4.1 (resolving alongside ITensors v0.9.30 / NDTensors v0.4.28):
  the full test suite — including every MPS/MPO, Pauli-space, and TEBD
  conversion — passes unchanged. The existing `ITensors` (`0.7, 0.8, 0.9`) and
  `KrylovKit` (`0.8, 0.9, 0.10`) bounds already cover ITensorMPS 0.4.x's
  requirements, so no other compat entries needed to change (#14).
