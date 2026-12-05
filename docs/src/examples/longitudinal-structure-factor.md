# Longitudinal Structure Factor

The zero-temperature longitudinal structure factor of a periodic spin chain
has a discrete Lehmann representation

```math
S^{zz}(q,\omega) =
\sum_n \bigl|\langle n|S_q^z|0\rangle\bigr|^2
\delta\bigl(\omega - (E_n-E_0)\bigr),\qquad
S_q^z = \frac{1}{\sqrt{L}} \sum_{j=0}^{L-1} e^{iqj} S_j^z.
```

This normalization gives an integrated weight of
``\langle 0|S^z_{-q}S^z_q|0\rangle``. The example uses physical spin-1/2
operators, with eigenvalues ``\pm 1/2`` for `spin("z")`.

## Choose the Target Momentum Sector

Let ``T`` move the spin at site ``j`` to site ``j+1``. In EDKit's one-site
translation convention, the integer label `k` corresponds to
``T|k\rangle = e^{-2\pi i k/L}|k\rangle``. For ``q = 2\pi m/L``,
relabeling the sites in the Fourier sum gives
``T S_q^z T^{-1}=e^{-iq}S_q^z``. Thus, if the ground state has label `k0`,
``S_q^z|0\rangle`` has label `mod(k0 + m, L)`. The Fourier spin operator
preserves total magnetization.

The runnable example uses an eight-site antiferromagnetic Heisenberg ring at
half filling, with ground-state label `k0 = 0` and `m = 3`. It first finds
the lowest eigenpair of `H0` by [matrix-free Lanczos](../getting-started.md#Find-the-Ground-State).
After checking convergence and the original eigenvalue residual, it makes the
transferred state directly in `Bq`.

```julia
Szq = operator([cis(q * (j - 1)) * spin("z") / sqrt(L) for j in 1:L], Bfixed)
ϕq = transition_action(Szq, Bq, B0, ψ0)
```

Here `B0` is the ground-state sector, `Bq` is the target sector, and `Bfixed`
is the half-filled basis with all momenta. [`transition_action`](@ref) evaluates
the cross-sector matrix elements of the local terms.

## Compute and Check the Lehmann Lines

For this small ring, diagonalize the target Hamiltonian `Hq` to resolve each
discrete line.

```julia
spectrum = eigen(Hermitian(Array(Hq)))
frequencies = spectrum.values .- E0
weights = abs2.(spectrum.vectors' * ϕq)
@assert isapprox(sum(weights), norm(ϕq)^2; atol = 1e-12, rtol = 0)
```

The sum rule follows from completeness in the target sector. To check the
momentum selection itself, the script also applies ``S_q^z`` in the entire
half-filled space and verifies that embedding `ϕq` reproduces the resulting
vector. The script compares the line energies and weights with a dense solve
in that larger space. At a degenerate energy, the physically meaningful
weight is the sum across the eigenspace. The script prints four lines with
weights above its numerical cutoff of ``10^{-10}``, with total weight
approximately `0.3263617993`.

Run from the repository root after instantiating the project environment.

```sh
julia --project examples/Models/LongitudinalStructureFactor.jl
```

[LongitudinalStructureFactor.jl](https://github.com/jayren3996/EDKit.jl/blob/main/examples/Models/LongitudinalStructureFactor.jl).
