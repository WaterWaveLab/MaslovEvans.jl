<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

This file records changes to MaslovEvans.jl.

## v0.1.1 (2026-12-30)

The integration test for the quickstart script and model catalogue now passes the active test project to its subprocesses so that `Pkg.test("MaslovEvans")` passes cleanly inside read-only installed package depots on Julia 1.10 and Julia 1.13.

## v0.1.0 (2026-12-30)

The initial release provides spectral calculations for local travelling-wave equations and regular boundary problems. Runtime dependencies are `WaterWaveBase`, `WaveTimeSteppers`, `LinearAlgebra` and `Random`. The licence is `AGPL-3.0-only`.

### Maslov indices and real Evans functions

The Hamiltonian solvers combine sparse compounds, Plücker–Maslov forms, exterior integration and ortho-symplectic QR. The default selects exterior algebra through dimension six. A sampled monotonicity check and eigenvalue straddling help distinguish exact counts from lower bounds. Periodic power iteration reports convergence separately from numerical hyperbolicity. Souriau subangles locate resolved regular crossings on fronts.

### Complex spectra and wave diagnostics

The Evans evaluators include compound shooting, Hamiltonian symplectic pairing and continuous orthogonalization with Kato transport. The contour routine checks closure, sampled modulus and phase increments. A finer initial mesh can reveal turns missed by adaptive sampling. The Bromwich path is open. Root refinement returns a vector of secant or Müller results.

The package also provides Lazutkin–Treschev transversality, Maslov parity, multi-pulse predictions, Gorshkov–Ostrovsky interactions, the Hamiltonian–Krein index and continuation through spectral edges. The [formulation catalogue](docs/src/models.md) gives assumptions, benchmarks and sources.

### Boundary problems and precision

The forced-KdV calculation separates the positive Hessian count from the unstable temporal count. The essential spectrum is `λ ⩽ −(F − 1)`. For `F = 1.2` and `β = −0.3` the fourth critical half-spacing is `6.46404` and the limiting increment is `1.43393`. Compact-interval shooting uses sixth-order extrapolated Cayley midpoint integration and QR with safeguarded secant and bisection refinement for monotone pencils.

The solvers support `Float32`, `Float64`, `Double64` and `BigFloat`. Machine types use LAPACK where available. Homoclinic and front index fields use `Float64`. The Typst manual and searchable pages share five worked tutorials. Tutorials 3 and 4 require `DoubleFloats` in the example environment.
