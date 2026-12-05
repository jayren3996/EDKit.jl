# Operators

The operator layer is the central interface of EDKit.

Instead of building a full matrix immediately, EDKit lets you specify local terms and where they act, then stores the result as an `Operator`.

## Why `Operator` Matters

An `Operator` keeps three things together:

- the local matrices,
- the sites each local matrix acts on,
- the basis in which the operator should act.

That means the same object can support:

- matrix-free application with `H * psi`,
- explicit dense conversion with `Array(H)`,
- explicit sparse conversion with `sparse(H)`.

## Constructing Operators

The main constructor is `operator(mats, inds, basis_or_length)`.

Example:

```julia
using EDKit

L = 6
h2 = spin((1.0, "xx"), (1.0, "yy"), (0.5, "zz"))

mats = fill(h2, L - 1)
inds = [[i, i + 1] for i in 1:L-1]

H = operator(mats, inds, L)
```

Repeated site patterns are merged automatically, which is convenient when you build a Hamiltonian by concatenating several contributions.

## Translation-Invariant Construction

For periodic translation-invariant models, `trans_inv_operator` is usually the cleanest interface:

```julia
using EDKit

L = 10
h2 = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
H = trans_inv_operator(h2, 1:2, L)
```

This takes one seed local term and translates it around the ring with periodic boundary conditions.

## The `spin` Helper

`spin` is the standard way to build local matrices.

Examples:

```julia
spin("X")
spin("zz")
spin((1.0, "xx"), (1.0, "yy"), (0.3, "zz"))
```

For spin-1/2 systems, uppercase Pauli-style labels like `"X"` and `"Z"` are supported, along with lowercase operator strings such as `"x"`, `"y"`, `"z"`, `"+"`, `"-"`, and `"1"`.

Multi-site strings are interpreted as Kronecker products in the written order.
Strings with an even number of `y` or `Y` factors produce real matrices.
A complex sector phase or coupling still promotes the assembled operator to a
complex type.

## Acting With Operators

For many workflows you do not need the full matrix:

```julia
using EDKit, LinearAlgebra

L = 8
H = trans_inv_operator(spin("zz"), 1:2, L)
psi = normalize(randn(ComplexF64, 2^L))

Hpsi = H * psi
```

Use `mul(H, psi)` for threaded multiplication. With a preallocated vector or
matrix, `mul!(target, H, input)` overwrites the destination with the action.
Use `mul!(target, H, input, 1, 1)` to add the result to the existing contents.

## Converting To Matrices

Use dense matrices when exact diagonalization is affordable:

```julia
Hdense = Array(H)
vals = eigvals(Hermitian(Hdense))
```

`Hermitian(H)`, `eigen(H)`, and `eigvals(H)` also construct the full dense
matrix. For a large Hermitian operator, use a matrix-free eigensolver to
compute a few eigenpairs and check their residuals in the original basis:

```julia
using KrylovKit

vals, vecs, info = eigsolve(ψ -> H * ψ, psi, 3, :SR; ishermitian=true)
residuals = [norm(H * v - λ * v) for (λ, v) in zip(vals, vecs)]
```

Use sparse matrices when you need explicit sparse storage or want to call sparse linear algebra routines:

```julia
using SparseArrays

Hsparse = sparse(H)
```

If you need control over the output buffer, `addto!` writes into an existing matrix.

## Operator As A Matrix-Free Hamiltonian

The same `Operator` you build for diagonalization can be fed directly into the
closed-system real-time propagator. There is no need to call `Array(H)` or
`sparse(H)` first; [`timeevolve`](@ref) uses the matrix-free `mul!` path
under the hood.

```julia
using EDKit, LinearAlgebra

L = 10
B = TensorBasis(L = L, base = 2)
H = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy"), (0.7, "zz")), 1:2, B)

ψ0 = productstate([iseven(i) ? 0 : 1 for i in 1:L], B) .+ 0.0im
ts = collect(range(0.0, 2.0; length = 21))
ψs = timeevolve(H, ψ0, ts; tol = 1e-10)
```

This works identically when `H` is built on a symmetry-reduced basis: the
operator already knows how to act inside the sector, and the Krylov
propagator inherits that behavior for free.

See [Time Evolution](time-evolution.md) for the full story, including
accuracy controls, diagnostics, and when to prefer `timeevolve` over the
older `EDKit.expv` helper.

## Working In Symmetry Sectors

The same construction functions work with reduced bases:

```julia
using EDKit

B = basis(L = 12, N = 6, k = 0)
h2 = spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz"))
H = trans_inv_operator(h2, 1:2, B)
```

With embedding `E` from the sector into the product basis, `operator` and
`trans_inv_operator` represent `E' * H * E`. This applies to individual local
terms as well as symmetry-preserving sums. To construct a block between two
different sectors, pass `DoubleBasis(target, source)` as the basis. See
[Maps and Symmetrizers](maps.md) for examples.

For a same-sector translation calculation, EDKit can act on one representative
per orbit when it verifies that translating the stored local terms reproduces
the same sum. Other symmetry combinations use all distinct product states in
each source orbit, which can increase the cost of each application.

## Performance Tips

### Repeated matrix-free products

For a single vector, use `H * x` or `mul!(y, H, x)`. Large product spaces
with local terms and common binary occupation sectors can use the faster
kernels directly, reading the current terms on each call. To reuse the setup
across products with a fixed Hamiltonian, prepare its action once:

```julia
A = matrixfree(H)
mul!(y, A, x)
ψt = timeevolve(A, ψ0, 0.5)
```

`timeevolve(H, ψ0, t)` also prepares the action automatically. A prepared
action can be passed as a callable to other iterative solvers. Rebuild it
after changing local matrices or their site lists. Treat the basis as
read-only while using the action.

Full product spaces reuse each local matrix element across runs of spectator
configurations, including for different local dimensions. In supported
projected spaces the plan maps product configurations to basis coordinates.
For a symmetry sector the plan can store the orbit phases and rows. Only when
the local terms preserve the symmetry can one representative replace the
whole orbit. Unsupported bases and symmetry lookups exceeding the
preparation budget use the generic orbit action.

Preparation may retain local transition tables, a diagonal vector, and
basis lookup tables. The latter can be appreciable even for a sparse Hamiltonian.
The cost of each matrix-free product depends on the local terms and the basis.
A CSC product can be faster when its entries fit in memory. Include its
construction time when comparing complete evolutions.

### Explicit sparse multiplication

Call `sparse!(H)` once to cache the explicit sparse representation.  All
subsequent `*`, `mul`, and `mul!` calls will use the cached sparse matrix
automatically for vector and matrix inputs:

```julia
H = trans_inv_operator(spin((1.0, "xx"), (1.0, "yy"), (1.0, "zz")), 1:2, basis)

sparse!(H)             # one-time cost
result = H * states    # now uses fast sparse matrix-matrix multiply
clear_sparse_cache!()  # release memory when done
```

Call `sparse!(H)` again to refresh the cached matrix after editing the local
terms in place.

**When not to use `sparse!`:**  For very large Hilbert spaces, the sparse
matrix itself may consume significant memory (e.g. ~50 MiB for a
half-filled L=20 chain).  In those cases, stay with the matrix-free path or
call `sparse(H)` once and manage the matrix yourself.

### Threaded multiplication

For the matrix-free path, `mul(H, psi)` parallelizes over basis states
using Julia threads.  Launch Julia with multiple threads
(`julia -t auto`) to benefit:

```julia
psi = randn(ComplexF64, size(H, 1))
result = mul(H, psi)   # threaded matrix-free application
```

EDKit achieves thread safety through explicit buffer passing rather than
locks.  Each thread allocates its own lightweight digit buffer
(`similar(b.dgt)`, just `L` integers) and passes it through the
computation chain.  This avoids both the synchronization overhead of
locks and the memory cost of copying the entire basis object per thread.
See [The Digit Buffer and Thread Safety](bases.md#The-Digit-Buffer-and-Thread-Safety)
for details.

### Choosing the right interface

| Goal | Recommended call |
|------|-----------------|
| One-off action on a vector | `H * psi` |
| Threaded vector action | `mul(H, psi)` |
| Repeated matrix actions (eigenvectors, etc.) | `sparse!(H)` then `H * M` |
| Full diagonalization of small systems | `Array(H)` or `sparse(H)` |
| In-place action | `mul!(target, H, v)` |
| In-place accumulation | `mul!(target, H, v, 1, 1)` |
| Closed-system real-time evolution | `timeevolve(H, psi0, t)` |

## When To Use Which Interface

- Use `spin` to define local building blocks.
- Use `operator` when terms act on specific site lists.
- Use `trans_inv_operator` when one local term is repeated by translation symmetry.
- Use `Array(H)` or `sparse(H)` only when you really want an explicit matrix.
- Use `H * psi` or `mul(H, psi)` when you want to stay matrix free.
- Use `sparse!(H)` when you will multiply the same operator by matrices repeatedly.
