# Utilities

EDKit ships several smaller helpers. They cover four areas:

- spectral statistics,
- basis-space product-state preparation,
- lightweight exponential actions for small problems,
- quantum inverse method utilities.

For serious closed-system real-time dynamics, use the dedicated
[Time Evolution](time-evolution.md) layer rather than the lightweight
exponential helpers on this page.

## Spectral Statistics

`gapratio` and `meangapratio` compute the adjacent-gap ratio statistics often used in level-statistics studies.

```julia
using EDKit

E = sort(randn(20))
r = gapratio(E)
rbar = meangapratio(E)
```

The input spectrum should already be sorted.

## Product States In A Basis

`productstate(v, B)` projects a product configuration `v` onto basis `B`
and returns a unit vector when the projection is nonzero. The digits in
`v` label local states starting at zero.

```julia
using EDKit

B = basis(L = 6, N = 3)
psi = productstate([0, 1, 0, 1, 0, 1], B)
```

This is useful when you want a simple initial state inside a constrained or
symmetry-aware basis without manually working out the representative index.

Use `productstate(v, B; normalize=false)` to keep the projection amplitude.
The squared norm of that vector is the sector weight. A configuration can
have weight in multiple momentum sectors. A zero projection returns a
zero vector with `normalize=false` and raises an error with the default.

There is also an ITensor-side `productstate(sites, states)` method for building
product MPS objects from local state vectors.

## Matrix Exponentials For Quick Experiments

`EDKit.expm` and `EDKit.expv` provide lightweight truncated-Taylor
approximations for matrix exponentials and exponential actions on vectors or
matrices.

```julia
using EDKit

A = randn(4, 4)
v = randn(4)

U = EDKit.expm(A; order=12)
w = EDKit.expv(A, v; order=12, λ=0.1)
```

These helpers use a scaled, fixed-order Taylor expansion with no adaptive
error control. `EDKit.expm` forms the exponential matrix.
`EDKit.expv` applies the Taylor polynomial repeatedly to a vector or block,
using working memory proportional to that input and preserving sparse storage
for `A`.

They are **not** the right tool for real-time dynamics of a many-body
Hamiltonian:

- there is no adaptive error control,
- there is no Krylov subspace that would let you reuse work across output times,
- errors can accumulate as the scale and number of steps increase.

For demanding closed-system many-body dynamics, prefer the adaptive
Krylov/Lanczos propagator documented in [Time Evolution](time-evolution.md).
It works directly on matrix-free EDKit `Operator`s, reuses one Lanczos basis
across many output times, and exposes a principled tolerance control.

Use `EDKit.expm` / `EDKit.expv` when:

- the operator is small and already explicit,
- you want a quick one-liner,
- or you are writing a reference against which to check a heavier method.

Use [`timeevolve`](@ref) for everything else.

## Quantum Inverse Method Helpers

`covmat` and `qimsolve` support inverse problems where you want to recover or
constrain a Hamiltonian from target state data.

`covmat(ops, v)` builds the covariance matrix of a list of operators on one
target state or an ensemble of target states. `qimsolve(ops, v; tol=...)` then
returns orthonormal columns of operator coefficients. Each column represents a
direction whose measured variance is at most `tol`.

```julia
using EDKit, LinearAlgebra

ops = [Hermitian(randn(4, 4)) for _ in 1:3]
psi = normalize(randn(4))

C = covmat(ops, psi)
sol = qimsolve(ops, psi; tol=1e-7)
```

The operator list may contain dense matrices or EDKit `Operator` objects, and
the target data may be one vector or a matrix whose columns represent several
target states.

For a matrix of target states, `covmat` uses the supplied column amplitudes in
`ρ = v*v'/size(v,2)`. Unit-norm columns give an equally weighted mixture. Thus a zero-variance operator must have the same eigenvalue
on all the states. To find an operator for which each state is an eigenstate,
possibly with different eigenvalues, use [`eigenstate_operators`](@ref):

```julia
Z = [1.0 0; 0 -1]
states = [1.0 0; 0 1]
fit = eigenstate_operators([Z], states; objective=:each_state)
fit.values  # approximately [0]: both columns are eigenstates of Z
```

The new function normalizes each state, supports weights, and also provides
`objective=:mixture`. Its default `metric=:coefficients` is inexpensive and
supports matrix-free EDKit operator action, but depends on how candidates are
scaled. `metric=:operator` uses their physical Hilbert–Schmidt overlap and
removes dependent operators. This metric requires dense matrices.

## Conserved and Slow Operators

[`conserved_operators`](@ref) searches linear combinations of supplied
operators for small commutators with a fixed Hamiltonian. Its eigenvalues are
`tr([H,Q]'[H,Q]) / tr(Q'Q)`. The overlap of the candidates is included in the
normalization, and zero or dependent operator directions are removed.

Construct a finite-support candidate using `operator`, or construct an
extensive charge by translating a local density with `trans_inv_operator`.
For example, the periodic XXZ chain has a conserved range-three energy current.
The six candidates below let the search find it without supplying the current:

```julia
using EDKit, LinearAlgebra

L = 6
B = TensorBasis(L=L, base=2)
h = spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz"))
H = trans_inv_operator(h, 2, B)
strings = ("xyz", "xzy", "yxz", "yzx", "zxy", "zyx")
ops = [trans_inv_operator(spin(s), 3, B) for s in strings]
result = conserved_operators(H, ops)

# Each column gives coefficients in the order of `ops`.
result.values
result.vectors[:, 1]
```

For sparse inputs, the search can form the commutators with sparse matrix
products and retain just the matrix coordinates where a search column is
nonzero. It still uses the full Hilbert-space dimension for trace
normalization. Dense inputs and products with substantial fill can use the
dense path. The number of retained coordinates and candidates determines
the size of the residual SVD. Candidate scales are normalized before
identifying dependent directions. `result.rank`, `result.discarded`, and
`result.residuals` help diagnose the solution. Use `exclude=[H]` to restrict
the search to operators Hilbert–Schmidt orthogonal to a known charge. With
real coefficients, both `conserved_operators` and `eigenstate_operators`
constrain the real part of the Hilbert–Schmidt inner product. With complex
coefficients, they constrain the full inner product. Both compare the overlap
with the full norm of each exclusion, including components outside the
candidate space. The relative rank tolerance applies to singular values after
candidate scaling.

In the operator metric, a projected direction near the roundoff scale can be
recomputed from its stored local terms before normalization. Diagonal local
matrix elements enter as an average over the distinct configurations of an
orbit. For ordinary local spin matrices and a pure translation of order at
most 64 with a known exact character, the search can also distinguish exact
phase cancellation from a small surviving matrix element. This includes
`basis(L=..., k=...)` and the real momentum sectors of `TranslationalBasis`.
Other phase actions use the usual numerical projection. An explicit matrix
supplies its own coordinates. The coefficient metric continues to measure
residuals for the represented input matrices.

Exact phase cancellation is tested before rounding a surviving value to the
output type. An accuracy error identifies an unresolved nonzero entry. On
Julia 1.10 and 1.11 the caller can retry with higher `BigFloat` precision.
The default real coefficients require Hermitian candidates; use
`coefficients=:complex` for a general operator space. Operators constructed in a constrained or symmetry
basis are searched within that basis, so the result describes conservation
within that subspace. Identity, the Hamiltonian itself, and other already-known
charges will appear as zero modes whenever they lie in the candidate space.
