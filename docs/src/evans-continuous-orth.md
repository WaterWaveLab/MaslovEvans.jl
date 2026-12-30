<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Complex Evans functions, continuous orthogonalization, and Kato tracking

An Evans zero occurs when a solution decaying on the left also decays on the right.

Start with a closed contour to count zeros, then refine an individual root and check its sensitivity to the shooting interval. See [evans-engines](@manual) for the derivations and the [viscous Evans and Kato tutorial](tutorial-viscous-evans-kato.md) for a worked calculation.

## Choose an evaluator

The default [`evans_function`](@ref) uses [`evans_continuous_orth`](@ref) on general systems and [`evans_symplectic`](@ref) on Hamiltonian systems. Only Hamiltonian systems accept `method = :symplectic`. This method uses the bilinear Gram determinant of [Chardard2015](@cite), Section 8.1. For small systems [`evans_compound`](@ref) offers an independent check by exterior shooting as in [Bridges2002](@cite) and [Chardard2009a](@cite), Section 3.6.

The continuous method separates a frame from its radial determinant as in [Humpherys2006a](@cite) and [Ledoux2010](@cite). Choose `variant = :drury`, `:davey` or `:bridges_reich` for differential orthogonalization. The discrete `:polar` variant ignores `damping`. All three Evans evaluators take `steps` on each side of `match_x`. The real Maslov solvers use `steps` over the full interval. The determinant is `r.value * exp(r.log_scale)`. When the scale is large, compare logarithms of magnitudes to avoid overflow.

For a trace-free system, shifting the matching point by ``\Delta x_0`` multiplies the rescaled exterior determinant by ``\exp(-(\sigma_{+}+\sigma_{-})\Delta x_0)``. The growing rates on the left and decaying rates on the right sum to zero for a pulse. For a front the value can change while the zeros stay fixed.

## Count turns without losing the phase

The routine [`kato_track_subspace`](@ref) approximates ``R'=[P',P]R`` from [Kato1995](@cite), Section II.4.2. Ordered Schur–Sylvester projections tolerate eigenvalue collisions within a separated group. The continuous option extrapolates local intertwiners over a full step and two half steps. The discrete option applies the next projection to the current basis. The field `.analytic_defect` measures membership in the final range. Check the closure of the transported basis separately.

Choose a counterclockwise [`circle_contour`](@ref), [`rectangle_contour`](@ref) or [`semicircle_contour`](@ref). The vertical [`bromwich_contour`](@ref) is open and cannot give a reliable winding by itself. Require constant splitting ranks, analyticity on and inside the contour and a nonzero determinant on the boundary.

In [`evans_contour`](@ref) the keyword `method` selects the evaluator. Keep `kato = true` and inspect `.winding_number`, `.reliable`, `.min_modulus` and `.max_phase_jump`. The routine bisects intervals with large sampled phase jumps. For example, ``D(\lambda)=\lambda^8`` completes eight turns on a unit circle but takes the same value at eight equally spaced angles. Even `reliable = true` can miss these turns. Repeat with a denser initial path and refine the spatial mesh independently.

## Check a growth rate and its normalization

Run `sys = good_boussinesq_system(0.4)` and `w = evans_contour(sys, circle_contour(0.16, 0.05); method = :continuous_orth, L = 16.0, steps = 512)`. Expect one turn. To refine the enclosed root run `r = only(evans_zeros(sys, 0.155; method = :secant, evans_method = :continuous_orth, L = 16.0, steps = 2048))`. The function [`evans_zeros`](@ref) returns a vector even for one guess. Here `method` chooses `:secant` or `:muller` and `evans_method` chooses the evaluator. Check `r.converged` and `r.evans_value` before reporting `r.root`.

For the good Boussinesq equation in [Humpherys2006a](@cite), the infinite-line growth rate is ``\lambda(s)=\sqrt{3}(1-4s^2)/4`` for ``\lvert s\rvert<1/2``. To check it directly, put ``k=\sqrt{1-s^2}/2`` and substitute the second derivative of ``\exp(-\sqrt{3}sx/2)/\cosh(kx)`` into the spectral equation. At ``s=0.4`` this gives ``9\sqrt{3}/100\approx 0.15588457``. Shooting at ``L=8`` gives about ``0.1554314``, while a refined calculation at ``L=16`` recovers the infinite-line value to eight decimal places.

For a viscous Burgers shock, integrated coordinates remove the translational zero as explained by Zumbrun in [Bressan2011](@cite), Section 4.1. With ``k=(u_{-}-u_{+})/(4\nu)``, [`burgers_shock_evans_exact`](@ref) gives ``-2\sqrt{k^2+\lambda/\nu}`` before Kato rescaling. Compare determinant values only after matching the normalization. A nonzero analytic factor preserves the roots.

## Evans evaluators, Kato tracking, and root finders

```@docs
EvansEvaluation
KatoBasisPath
WindingResult
EvansRootResult
kato_track_subspace
evans_continuous_orth
evans_compound
evans_symplectic
evans_function
semicircle_contour
rectangle_contour
circle_contour
bromwich_contour
evans_contour
evans_zeros
```

## Non-Hamiltonian and viscous shock benchmarks

```@docs
good_boussinesq_system
viscous_burgers_shock_system
burgers_shock_evans_exact
```
