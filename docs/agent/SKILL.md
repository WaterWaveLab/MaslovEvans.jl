<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# MaslovEvans.jl workflow

Use this package for a local one-dimensional spatial eigenvalue equation or a regular boundary problem on a compact interval. Start with the [agent guide](../../AGENTS.md) for the sign conventions and the [formulation catalogue](../src/models.md) for the hypotheses and sources.

## Choose the spectral problem

Use `HamiltonianSpatialSystem` for `J u_x = C(x, λ) u` with symmetric `C` and `J = [0 −I; I 0]`. Use `GeneralSpatialSystem` for a general `u_x = A(x, λ) u`. Confirm hyperbolicity of the limiting matrices before shooting. For the LW–SW benchmark with `c > 4ν > 0` the gap is `λ < 2ν` in the monotone case and `−c < λ < 2ν` in the indefinite case.

Construct the profile and all inputs in the target precision. Machine types `Float32` and `Float64` use LAPACK where available. Generic routines support `Double64` and `BigFloat`. Homoclinic and front indices are stored as `Float64`. Tutorials 3 and 4 require `DoubleFloats` for `Double64`. Run them in the instantiated `--project=test` environment.

## Count and refine

For a Hamiltonian pulse call `maslov_index(sys, λ; check_mono = true)`. The default uses exterior algebra through dimension six and QR above six. The keyword `steps` covers the full interval `[−L, L]`. With the default `check_mono = false` the field `.monotonicity` is `nothing`. Inspect `.status` and `.exact_count_valid` on the sampled verdict. Verify the sign of `∂_λ C` across the interval and avoid straddled endpoints. Read `.count`, `.exact` and `.lower_bound` from `count_eigenvalues_maslov`. An indefinite pencil can hide crossings of opposite signs.

For two-sided Evans shooting use `steps` per side. The evaluator is `method` in `evans_function` and `evans_contour`. Choose `:continuous_orth` or `:compound` for either system type. Only Hamiltonian systems accept `:symplectic`.

Use a counterclockwise closed circle, rectangle or semicircle. The path `bromwich_contour` is open. Require constant splitting ranks and an analytic determinant on and inside the contour with no boundary zeros. Keep Kato tracking and adaptive refinement enabled. Inspect `.winding_number`, `.reliable`, `.min_modulus` and `.max_phase_jump`. Repeat with denser initial nodes because complete turns can escape a finite mesh even when `.reliable` is true.

For `evans_zeros` specify the root iteration with `method = :muller` or `method = :secant` and select the evaluator with `evans_method`. The result is a vector even for a single guess. Check each `.root`, `.converged` and `.evans_value`. Verify convergence as the domain and mesh change independently.

## Handle special cases

A periodic stall can reflect weak hyperbolicity or loss of hyperbolicity. Increase `max_periods` and refine `steps_per_period`. A finite plateau in `.converged_limit` needs confirmation on longer periods. Resolve regular front crossings and check the transversality sign before interpreting a half-index.

Use a nonsingular constraint matrix for the Hamiltonian–Krein count. At an edge select `λ = λ_branch ± γ²` from dispersion. The Schrödinger example uses `λ = 1 − γ²`. For the forced-KdV Hessian the essential spectrum is `λ ⩽ −(F − 1)`. At `F = 1.2` and `β = −0.3` expect the fourth critical half-spacing `6.46404` and limiting increment `1.43393`. Distinguish Hessian counts from growing temporal modes.

For a compact interval supply separated Lagrangian frames and a monotone pencil to `SturmLiouvilleProblem`. The default shooting method uses sixth-order extrapolated Cayley midpoint steps, positive-diagonal QR and safeguarded secant and bisection refinement. Increase both `steps` and `n_scan` before trusting the spectrum.
