<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Guide for software agents using MaslovEvans.jl

Start with the spectral equation and decide what a positive eigenvalue means. Temporal growth, a positive direction of a stationary Hessian and the rotation of a spatial plane answer different questions.

## Establish the problem and precision

Use `HamiltonianSpatialSystem` for `J u_x = C(x, λ) u` with symmetric `C`, `GeneralSpatialSystem` for `u_x = A(x, λ) u` and `SturmLiouvilleProblem` for a regular compact interval with separated Lagrangian boundary frames. The package handles local one-dimensional equations. Use `WaveStability.jl` for nonlocal or higher-dimensional spectra, `WaveOrbits.jl` for orbit collocation and `VariationalWaves.jl` for symbolic derivations.

The convention is `J = [0 −I; I 0]`, `B = J⁻¹ C` and `Ω(u,v) = uᵀ J v`, even for complex columns. The phase of `det(U − iV)/det(U + iV)` for `W = [U; V]` gives the Maslov angle. A frame `Q` can be rectangular. The Souriau matrix `Q_S = (U − iV)(U + iV)⁻¹` is square. Keep state scaling and units consistent across the limiting matrices and profile.

The runtime uses `WaterWaveBase`, `WaveTimeSteppers`, `LinearAlgebra` and `Random`. Use `Float32` or `Float64` with LAPACK where available, or use generic routines for `Double64` and `BigFloat`. Set the precision before constructing profiles, parameters, domains, quadrature nodes and guesses. The homoclinic and front `.maslov_index` fields and `.maslov_at_zero` in the transversality result use `Float64`. Periodic indices use `Int`. Tutorials 3 and 4 require `DoubleFloats` for `Double64`. Use the instantiated `--project=test` environment to run them.

## Count crossings of a Hamiltonian pulse

First choose a gap where the limiting matrices are hyperbolic. For the LW–SW pulse with `c > 4ν > 0` the monotone gap is `λ < 2ν` and the indefinite gap is `−c < λ < 2ν`. The six-dimensional monotone example at `c = 1`, `ν = 0.2` and `λ = 0.1` gives index three.

Call `maslov_index(sys, λ; check_mono = true)`. The default solver uses exterior algebra for `2n ⩽ 6` and QR for `2n ⩾ 8`. At dimension six compare `maslov_evans_exterior` and `maslov_evans_qr`. The parameter `steps` covers the entire interval `[−L, L]`. Refine the mesh and enlarge the interval separately. Inspect `.parity_ok`, `.lagrangian_defect`, `.orthogonality_defect` and `.straddled`. The default straddling samples either side of a suspected eigenvalue. Only apply `sign(D) = (−1)^I` away from zeros.

The field `.monotonicity` defaults to `nothing`. With checking enabled, or after `check_monotonicity(sys, xs, λ)`, inspect the verdict fields `.status` and `.exact_count_valid`. Establish the sign of `∂_λ C` throughout the interval separately because the test samples finitely many points. A positive semidefinite pencil counts upwards in `λ` and a negative semidefinite pencil counts downwards. Call `count_eigenvalues_maslov(sys, a, b)` with endpoints off the spectrum. Record `.count`, `.exact` and `.lower_bound`. When `.exact` is false the count supplies only a lower bound. An indefinite pencil can hide pairs of crossings.

## Match decaying solutions and count complex roots

Use `evans_function(sys, λ)` for a single evaluation. The default is `:continuous_orth` on general systems and `:symplectic` on Hamiltonian systems. Only Hamiltonian systems support `:symplectic`. Use `:compound` for an independent small-system comparison. The continuous variants are `:drury`, `:davey`, `:bridges_reich` and `:polar`. The last ignores damping. The two-sided evaluators take `steps` per side. Inspect `.converged`, `.stiefel_defect` and `.symplectic_defect` where applicable. The determinant equals `.value` times the exponential of `.log_scale`.

Choose a counterclockwise `circle_contour`, `rectangle_contour` or `semicircle_contour`. The vertical `bromwich_contour` is open and cannot supply a winding count by itself. Require constant ranks, complementary decay spaces, analyticity throughout the enclosed domain and no boundary zeros. Keep `kato = true` to transport bases through internal eigenvalue collisions. The keyword `method` in `evans_contour` selects the evaluator.

Record `.winding_number`, `.reliable`, `.min_modulus` and `.max_phase_jump`. A reliable sampled path can miss complete phase turns near a multiple zero. Repeat with a denser initial path even if adaptive refinement inserted no points. Then refine the spatial mesh and enlarge the domain. A winding of zero excludes only zeros inside the tested region under the argument-principle hypotheses.

The call `evans_zeros(sys, guess; method = :secant, evans_method = :compound)` returns a vector even for one guess. Here `method` is the root iteration, either `:secant` or `:muller`. The evaluator is `evans_method`. Inspect each `.root`, `.converged` and `.evans_value`, and check residuals under refinement.

## Distinguish a slow iteration from a change in the spectrum

For `periodic_maslov_index` a stall may indicate non-hyperbolicity or weak hyperbolicity. Increase `max_periods` and refine `steps_per_period`. At the translational mode use a known `seed_tangent`. The rate `|μ₂|⁻¹` assumes `n > 1` and transverse hyperbolicity. The field `.converged_limit` of `periodic_to_solitary_limit` reports only a finite plateau. For a front use `conjugate_points` or `front_maslov_index` and verify that regular crossings remain resolved on a finer mesh.

For a homoclinic orbit supply the full phase-space tangent to `lazutkin_treschev` and call `verify_maslov_parity`. Compare `.invariant_T` in the same normalization and inspect `.x_invariance_defect`. The routine `detect_homoclinic_bifurcation` brackets sign-changing candidates. Confirm the branch geometry independently. The empirical `multipulse_maslov_formula` takes gap codes, whereas `gorshkov_ostrovsky_interaction` uses physical separations.

For `hamiltonian_krein_index` require a nonsingular constraint matrix. Count positive real and first-quadrant roots with multiplicity and negative directions on the positive imaginary axis only. For `edge_bifurcation_analysis` choose the sheet using `λ = λ_branch ± γ²`. The unit Schrödinger example has `λ = 1 − γ²`.

## Check the boundaries and failure reports

The forced-KdV Hessian has essential spectrum `λ ⩽ −(F − 1)`. Its positive count is distinct from the number of growing temporal modes. At `F = 1.2` and `β = −0.3` the fourth critical half-spacing is `6.46404` and the limiting spacing is `1.43393`. Inspect `.critical_lengths` from `forced_kdv_critical_lengths`. On compact intervals `sturm_liouville_eigenvalues` assumes a monotone pencil. It combines sixth-order extrapolated Cayley midpoint integration, positive-diagonal QR and safeguarded secant and bisection steps. Refine `steps` and `n_scan` independently.

A numerical failure can return a false convergence flag or raise `MaslovEvansError`. Preserve `.method`, `.reason`, `.message`, `.iterations` and `.diagnostic` when reporting an exception. The [worked examples](docs/examples/) and [formulation catalogue](docs/src/models.md) give the checks and literature for each method.
