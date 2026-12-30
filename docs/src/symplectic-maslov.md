<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Symplectic Maslov index and ortho-symplectic QR

The Maslov index counts crossings with a sign, so an eigenvalue count needs a check on their direction.

The methods of [Chardard2009b](@cite) and [Chardard2011a](@cite) compute a real Evans function and the lifted angle of the unstable Lagrangian plane in the same integration. See [symplectic-maslov](@manual), the [Maslov and Morse tutorial](tutorial-maslov-morse.md) and the [QR tutorial](tutorial-highdim-qr-fronts.md).

## Select a representation and mesh

The default [`maslov_index`](@ref) uses [`maslov_evans_exterior`](@ref) for ``2n \leqslant 6`` and [`maslov_evans_qr`](@ref) for ``2n \geqslant 8``. Both are available for a comparison in six dimensions. The keyword `steps` covers the full interval ``[-L,L]``. To check the KdV7 wave of [Duffy1996](@cite), set `sys = kdv7_system(:sech6_sech4)` and run `maslov_evans_qr(sys, 0.05; L = 90.0, steps = 1200, integrator = :midpoint)`.

Exterior integration subtracts the sum of the free growing exponents. The midpoint QR solver takes positive diagonals in ``R``, corrects the log volume by the gain of the free discrete propagator and keeps the sign of the terminal pairing. Check `.lagrangian_defect`, `.orthogonality_defect` and `.parity_ok`. The Stiefel option integrates the log volume directly. A final multiplication by `exp(logscale)` can still overflow for an extreme potential.

## Decide whether a jump counts all eigenvalues

The field `.monotonicity` is `nothing` unless `check_mono = true`. Inspect `.status` and `.exact_count_valid` on the verdict from [`check_monotonicity`](@ref). The derivative ``\partial_{\lambda} C`` must have one sign over the entire interval. Finite samples can expose a sign change but cannot prove that condition for a nonlinear pencil.

The interval routine [`count_eigenvalues_maslov`](@ref) reports `.count`, `.exact` and `.lower_bound`. When `.exact` is false, read the count as a lower bound and inspect the Evans function for cancelling crossings. Near a zero the default straddling compares both sides and can return a half-integer. Move straddled endpoints away from zeros and check the count under refinement.

## Check the long-wave and short-wave gaps

For the LW–SW pulse with ``c>4\nu>0`` the monotone gap is ``\lambda<2\nu``. Set `sys = lwsw_system(1.0, 0.2; dim = 6)` and evaluate `maslov_index(sys, 0.1; L = 24, steps = 960, check_mono = true)`. The index is three. The coupled block contributes two and the independent phase channel contributes one.

Reversing the long-wave weight gives the indefinite problem of [Chardard2009a](@cite), Section 4.2, with gap ``-c<\lambda<2\nu``. For `lwsw_system(1.0, 0.21; dim = 4, monotone = false)` the indices at ``-0.1``, ``0.1`` and ``0.3`` are two, one and two. The endpoint change vanishes even though the Evans function changes sign twice.

## Monotonicity and Maslov–Evans solvers

```@docs
MonotonicityVerdict
MaslovResult
check_monotonicity
maslov_evans_exterior
maslov_evans_qr
maslov_index
maslov_sweep
count_eigenvalues_maslov
```

## Exact Hamiltonian benchmark systems

```@docs
poschl_teller_system
poschl_teller_evans_exact
poschl_teller_eigenvalues
lwsw_system
kdv7_system
kdv7_discriminant_locus
```
