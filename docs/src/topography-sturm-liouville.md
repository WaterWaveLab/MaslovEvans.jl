<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Forced-KdV table-top stability and Sturm–Liouville shooting

The half-spacing between two submerged obstacles controls how many positive directions the stationary forced-KdV Hessian has.

An odd count forces temporal instability under the index hypotheses. A positive even count leaves the question open. See [Chardard2011](@cite), Section 6, [krein-edge-topography](@manual) and the [Krein, edge and topography tutorial](tutorial-krein-edge-topography.md).

## Separate the Hessian count from temporal growth

For ``F>1``, ``\beta<0`` and ``L>0``, [`forced_kdv_tabletop_system`](@ref) builds the spatial equation for a plateau of width parameter ``2L``. The limiting Hessian has Fourier symbol ``-(F-1)-\xi^2/6`` by equation (2.5) of [Chardard2011](@cite). Its essential spectrum is therefore ``\lambda\leqslant -(F-1)``.

The result `.n_plus` from [`forced_kdv_rotation_count`](@ref) counts positive Hessian eigenvalues. The index relation ``n^{+}=N_{\mathrm{unst}}+N_{\mathrm{imag}}^{+}`` also includes an even contribution from imaginary modes. Only the first term counts temporally unstable modes.

Run `r = forced_kdv_critical_lengths(1.2, -0.3, 10)` with [`forced_kdv_critical_lengths`](@ref) and inspect `r.critical_lengths`. The fourth threshold is ``L_4(-0.3)\approx 6.46404``, whereas Table 1 prints ``6.46378``. The limiting spacing is ``\pi/(2\sqrt{6(F-1)})\approx 1.43393``. The field `r.L` is the final scan endpoint. Decrease the bracket tolerance and refine the integration mesh separately.

## Shoot a regular boundary problem

A [`SturmLiouvilleProblem`](@ref) specifies the symmetric pencil on ``[a,b]`` and separated Lagrangian boundary frames. The determinant from [`sturm_liouville_evans`](@ref) vanishes when the transported left frame meets the right plane. The default solver uses sixth-order extrapolation of Cayley midpoint steps and QR with positive diagonal. It returns `.evans_value` and `.maslov_index`.

The rotation argument of [Chardard2009a](@cite), Appendix G, and [Kapitula2013](@cite), Chapter 8, requires a monotone pencil with ``\partial_{\lambda}C`` of one sign throughout the interval. The routine [`sturm_liouville_eigenvalues`](@ref) splits rotation jumps, safeguards secant steps with bisection and returns repeated roots with multiplicity. The flag `.converged` concerns the finite shooting problem. Increase `steps` and `n_scan` independently and compare `.eigenvalues` and `.evans_residuals` before accepting closely spaced roots.

## Forced-KdV and Sturm–Liouville routines

```@docs
SturmLiouvilleProblem
ForcedKdVResult
SturmLiouvilleResult
forced_kdv_tabletop_system
forced_kdv_rotation_count
forced_kdv_critical_lengths
sturm_liouville_evans
sturm_liouville_eigenvalues
```
