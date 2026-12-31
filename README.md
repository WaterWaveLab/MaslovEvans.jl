<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# MaslovEvans.jl

A travelling wave has a localized growing mode if its temporal eigenvalue has positive real part and the associated disturbance decays at both spatial ends. MaslovEvans.jl finds such modes by matching the decaying solutions of a first-order spatial equation.

Use a Hamiltonian system `J u_x = C(x, λ) u` for real Maslov counts, a general system `u_x = A(x, λ) u` for complex Evans calculations, or a regular Sturm–Liouville problem for separated boundary conditions. The [online documentation](https://waterwavelab.org/docs/MaslovEvans/), [mathematical manual](https://waterwavelab.org/docs/MaslovEvans/manual.pdf), and [model catalogue](https://waterwavelab.org/docs/MaslovEvans/models.html) give the equations, proofs, assumptions and sources. The package belongs to Layer 3 of WaterWaveLab and depends on `WaterWaveBase`, `WaveTimeSteppers`, `LinearAlgebra` and `Random`.

## Count a known spectrum

Start Julia 1.10 or later in an environment containing `MaslovEvans`. The Pöschl–Teller well below has eigenvalues `−5`, `0` and `3`. Two of them lie below `0.5`. The interval from `−6` to `3.5` contains all three.

```julia
using MaslovEvans

sys = poschl_teller_system(3; c = 2.0)
res = maslov_index(sys, 0.5; L = 12.0, steps = 400, check_mono = true)
@assert res.maslov_index == 2 && res.parity_ok
@assert res.monotonicity.exact_count_valid
counts = count_eigenvalues_maslov(sys, -6.0, 3.5; L = 12.0, steps = 400)
@assert counts.exact && counts.count == 3
println(res.monotonicity.status, "  D = ", res.evans_value)
```

The real Maslov algorithms of Chardard, Dias and Bridges follow the rotation of a plane. The index difference counts all eigenvalues when crossings have one direction and the endpoints are resolved away from zeros. Without `check_mono = true` the field `res.monotonicity` is `nothing`. The verdict fields `.status` and `.exact_count_valid` describe a sampled sign check. Verify monotonicity over the whole interval. When `.exact` is false, interpret `.count` as `.lower_bound` and check the Evans zeros separately.

## Count and refine a growing mode

The good Boussinesq wave at speed `0.4` gives an independent check of continuous orthogonalization by Humpherys and Zumbrun with Kato transport. The analytic infinite-line growth rate is `9√3/100 ≈ 0.15588457`. Two initial meshes check that the sampled winding is stable.

```julia
using MaslovEvans

gb = good_boussinesq_system(0.4)
turns = [evans_contour(gb, circle_contour(0.16, 0.05; n_points = n);
                       method = :continuous_orth, L = 16.0, steps = 512)
         for n in (32, 64)]
@assert all(w -> w.reliable && w.winding_number == 1, turns)
println([(w.min_modulus, w.max_phase_jump) for w in turns])
roots = evans_zeros(gb, 0.155; method = :secant, evans_method = :continuous_orth,
                    L = 16.0, steps = 2048)
r = only(roots)
@assert r.converged && abs(r.root - 9sqrt(3)/100) < 1e-8
println("Growth rate = ", r.root, "  residual = ", abs(r.evans_value))
```

The keyword `method` in `evans_contour` chooses the evaluator. In `evans_zeros` it chooses `:secant` or `:muller`, and `evans_method` chooses the evaluator. Both general and Hamiltonian systems support `:continuous_orth` and `:compound`. Only Hamiltonian systems support `:symplectic`. The root finder returns a vector even for one guess. Check `.root`, `.converged` and `.evans_value` together. The real Maslov solvers use `steps` across the whole interval. The two-sided Evans solvers take that many on each side.

Use a positively oriented closed circle, rectangle or semicircle in an analytic domain with constant splitting ranks and no boundary zeros. The vertical `bromwich_contour` is open. Inspect `.winding_number`, `.reliable`, `.min_modulus` and `.max_phase_jump`. Whole turns can fall between samples even with `reliable = true`. Increase the initial contour resolution, refine the spatial mesh and move the boundaries out separately.

## Choose another calculation

The [Maslov guide](https://waterwavelab.org/docs/MaslovEvans/symplectic-maslov.html) explains the two LW–SW spectral gaps. For [periodic waves and fronts](https://waterwavelab.org/docs/MaslovEvans/periodic-fronts.html), distinguish a small multiplier gap from loss of hyperbolicity and resolve individual crossings. The [multi-pulse guide](https://waterwavelab.org/docs/MaslovEvans/transversality-multipulse.html) tests transversality and the empirical Kawahara rule. The [Hamiltonian–Krein and edge guide](https://waterwavelab.org/docs/MaslovEvans/krein-edge.html) explains constrained counts and the sign of the decay exponent.

The [forced-KdV and boundary guide](https://waterwavelab.org/docs/MaslovEvans/topography-sturm-liouville.html) distinguishes positive Hessian eigenvalues from temporal growth. The Hessian essential spectrum is `λ ⩽ −(F − 1)`. At `F = 1.2` the limiting half-spacing increment is `1.43393`. On compact intervals a monotone pencil permits rotation counting with sixth-order extrapolated Cayley midpoint steps, QR and safeguarded secant and bisection refinement. Check both the spatial mesh and spectral scan.

## Precision and verification

The solvers support `Float32`, `Float64`, `Double64` and `BigFloat`. Standard machine types use LAPACK where available. Homoclinic and front indices are stored as `Float64` and periodic indices as integers. Construct profiles, parameters and guesses in the target precision. Tutorials 3 and 4 require `DoubleFloats`, included in the test environment.

From a checkout, run `make test` to prepare the test environment and run the suite. Run `make tutorials` for the five worked examples. The command `make measure && make tutorials && make docs check` regenerates the measurements, examples, Typst manual and online pages. The output includes `docs/build/manual.pdf`, its Typst source and `docs/build/llms.txt`. The [agent guide](AGENTS.md) and [short workflow](docs/agent/SKILL.md) describe the result fields and failure checks.

## Licence and voluntary support

Dr. Denys Dutykh is the author of MaslovEvans.jl. The package is freely available for academic, educational, open-source and non-commercial use under the [GNU Affero General Public License v3.0 only](LICENSE) (`AGPL-3.0-only`). Eudaemonic Enterprises Inc. offers [commercial licences](COMMERCIAL.md) on request. See [voluntary maintenance support](SUPPORT.md) and [citation metadata](CITATION.cff).
