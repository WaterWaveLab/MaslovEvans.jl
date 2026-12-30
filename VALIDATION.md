<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Checking wave stability with MaslovEvans.jl

A small Evans residual can locate a root accurately on an interval that is too short for the wave. The good Boussinesq pulse illustrates the size of this effect. At speed `s = 0.4`, extending the shooting interval from `[−8, 8]` to `[−16, 16]` reduces the error in the growth rate from about `4.53 × 10⁻⁴` to `1.91 × 10⁻¹⁰`. The exact mode below makes both errors measurable.

## Checks on two Julia versions

The [test suite](test/runtests.jl) exercises `Float32`, `Float64`, `Double64` and `BigFloat`. Both Julia versions passed the same assertions. The five [tutorials](docs/examples/) each contain five acts with numerical checks and produced identical printed results.

| Check | Julia 1.13.6 | Julia 1.10.14 |
|---|---:|---:|
| Assertions passed | 2,153 of 2,153 | 2,153 of 2,153 |
| Method ambiguities detected | 0 | 0 |
| Complete tutorials | 5 of 5 | 5 of 5 |
| Exported docstrings with passing examples | 102 of 102 | 102 of 102 |
| Module example | Passed | Passed |

From the package directory with the test environment prepared, run `julia --startup-file=no -O0 --project=test test/runtests.jl` and `make tutorials`. Select another executable with `make tutorials JULIA=/path/to/julia`. In an environment containing Documenter and MaslovEvans, run the docstring checks with `Documenter.doctest(MaslovEvans; manual=false)` after loading both packages.

## Exact solutions and independent checks

The [good Boussinesq spectral equation](docs/manual/evans_engines.typ) follows [Humpherys and Zumbrun (2006)](https://doi.org/10.1016/j.physd.2006.07.003), Section 4. For speeds `−1/2 < s < 1/2`, put `k = √(1 − s²)/2` and `y(x) = exp(−√3 s x/2) sech(kx)`. Substituting `u = y″` makes the residual vanish identically at `λ(s) = √3 (1 − 4s²)/4`. The inequality `3s² < 1 − s²` ensures decay at both ends. At speed `0.4` the exact growth rate is `9√3/100 ≈ 0.1558845727`.

| Half-length | Steps per side | Computed growth rate | Absolute error against the whole line |
|---|---:|---:|---:|
| Short interval, 8 | 1,024 | 0.155431409204 | 4.53 × 10⁻⁴ |
| Extended interval, 16 | 2,048 | 0.155884572491 | 1.91 × 10⁻¹⁰ |
| Fine mesh, 16 | 4,096 | 0.155884572491 | 1.91 × 10⁻¹⁰ |
| Longer interval, 24 | 4,096 | 0.155884572681 | 2.08 × 10⁻¹⁴ |

These runs use `evans_zeros` with initial guess `0.155`, secant iteration, continuous orthogonalization, `variant = :drury` and `integrator = :dp54`. The short interval reproduces `0.15543141` in Table 1 of [Ledoux, Malham and Thümmler (2010)](https://doi.org/10.1090/S0025-5718-10-02323-9). At `L = 16` both meshes give `0.1558845725` to ten decimal places. The [opening figure](docs/figures/hero_maslov_evans.svg) uses a separate polar calculation with 512 steps per side, giving `0.155885` at the displayed precision.

Independent algebraic checks used exact polynomial arithmetic and 58 decimal digits for numerical comparisons. The scalar Evans functions and the two normalizations of each coupled determinant below agreed with 256-bit Julia evaluations to absolute error below `10⁻⁵⁵`. The accuracy of spatial integration depends separately on the mesh and interval.

| Problem | Independent check | Result |
|---|---|---|
| Reflectionless Pöschl–Teller well | Factor the Jost solutions of `−u″ + (4 − 12 sech² x)u = λu` with `μ = √(4 − λ)`. | The product of `(μ − j)/(μ + j)` for `j = 1, 2, 3` gives zeros at `−5, 0, 3` and `D(1.5) ≈ 0.0081561259668`. |
| Duffy–Parkes seventh-order KdV waves | Substitute the two profiles in equations (8.12) and (8.13) of [Chardard, Dias and Bridges (2011)](https://doi.org/10.1016/j.physd.2011.05.014) using rational coefficients and `t = tanh(kx)`. | Every coefficient of `σφ⁽⁶⁾ − φ⁽⁴⁾ + φ″ + φ²/2 − cφ` vanishes on both branches. |
| Two coupled reaction–diffusion pulses | Evaluate the transverse Jost pairing at coupling `p = 1`. | The Lazutkin–Treschev invariant is `1.306394529484` in the published normalization and `8.375475626411 × 10⁻⁶` at unit volume. |
| Three coupled reaction–diffusion pulses | Diagonalize the weighted ring with couplings `(0.6, 1.1, 0.4)` and multiply the two transverse pairings. | The published value is `0.396019338467`. The unit-volume value is `−2.106607278008 × 10⁻⁸` with the package frame order. |
| Integrated viscous Burgers shock | Use end states `1, −1`, viscosity `1` and the explicit modes `sech(x/2) exp(±μx)`, where `μ = √(1/4 + λ)`. | The determinant before Kato rescaling is `−2μ`. At `λ = 0.2` it is `−1.341640786500`. |
| Perturbed nonlinear Schrödinger phase operator | Solve `m(m + 1) = 2 + ε` and take `γ = m − 1`. | The expansion `γ = (√(9 + 4ε) − 3)/2 = ε/3 − ε²/27 + 2ε³/243 + O(ε⁴)` gives slope `1/3`. |

The reflectionless product and the edge calculation use [Kapitula and Promislow (2013)](https://doi.org/10.1007/978-1-4614-6995-7), Sections 9.3.2 and 9.5. Both sheets give `λ = 1 − γ²`. The sign of `γ` distinguishes the bound state from the resonance, with a [separate threshold at zero](docs/figures/krein_edge_fkdv.svg). The Burgers determinant uses the explicit normalization in [Zumbrun (2011)](https://doi.org/10.1007/978-1-4419-9554-4), Section 4.1, page 133.

For the [coupled pulses](docs/figures/transversality_multipulse.svg), Sections 7 and 12 of [Chardard and Bridges (2015)](https://doi.org/10.1088/0951-7715/28/1/77) specify the polynomial bases. Use `normalization = :unit` when comparing the exact invariant with `lazutkin_treschev` for the derivative of the common `sech² x` pulse. Reversing two groups of three columns changes the sign in six dimensions. The two-component determinant changes sign at `p = −3/2, 0, 5/2`.

## Critical half-spacings for forced KdV

For Froude number `F = 1.2` and steepness `β = −0.3`, the distance between obstacles is `2L`. The [computed thresholds](docs/data/krein_edge_fkdv.csv) can be compared with Table 1 of [Chardard, Dias, Nguyen and Vanden-Broeck (2011)](https://doi.org/10.1007/s10665-010-9424-6), page 185.

| Threshold | Printed | Computed | Threshold | Printed | Computed |
|---|---:|---:|---|---:|---:|
| First | 2.36823 | 2.368220779 | Sixth | 9.32896 | 9.328959133 |
| Second | 3.65133 | 3.651318940 | Seventh | 10.7628 | 10.762785196 |
| Third | 5.04097 | 5.040960528 | Eighth | 12.1967 | 12.196697434 |
| Fourth | **6.46378** | **6.464043219** | Ninth | 13.6306 | 13.630627306 |
| Fifth | 7.89555 | 7.895545291 | Tenth | 15.0646 | 15.064560729 |

An independent shooting calculation integrated the displacement equation `u″ = 1.2[1 + tanh(0.3(x − L)) − tanh(0.3(x + L))]u` from the left with `u = 1` and `u′ = √1.2`. At the centre, odd-numbered thresholds satisfy `u′(0) = 0` and even-numbered thresholds satisfy `u(0) = 0`.

Taylor integration with 196-bit arithmetic from `−46` with step `1` and from `−54` with step `0.75` gave the same first 30 decimal places at all ten roots. The fourth root was `6.464043218583966394812666098787`. The largest difference from the unrounded rotation calculation was below `5.1 × 10⁻¹¹`. Only the fourth printed entry differs by more than `5 × 10⁻⁵`.

## Eight corrections and sign conventions

The [manual](docs/manual/symplectic_maslov.typ) discusses the corrections and the [bibliography](docs/refs.bib) identifies the publications. The first four entries use the preprint of the higher-dimensional Maslov paper by Chardard, Dias and Bridges. The last two refer to the forced KdV paper.

| Source and location | Check against the equations |
|---|---|
| Higher-dimensional Maslov paper, Section 4.2 | Expanding `det(U − iV)` gives the factor `(−i)^(n−r)` for a term with `r` upper indices, as in (4.4) and (4.5). |
| Same paper, Section 7, equation (7.4) | Row three is `(0, 0, 0, 0, 0, 1)`. The radical uses `(c₂ − c₃)²`, including in the 2015 paper on page 25. The second root is `σ₂ = γ`. |
| Same paper, Section 8.2 | Rows five and six of the KdV7 generator are `(0, 0, −1, 0, 0, 0)` and `(0, −1, 1, 0, 0, 0)`. These make `JA` symmetric. |
| Same paper, equation (2.6) and Figures 1, 2, 4 and 5 | The plotted staircases use the opposite winding orientation. With `J = [0 −I; I 0]`, positive spectral weight gives upward jumps. Figure 3 shows the discriminant. |
| Chardard and Bridges (2015), Section 12, page 24 | The Hamiltonian contains `2(u₁³ + u₂³ + u₃³)`. Differentiating the last term gives the required quadratic reaction. |
| [Chardard (2009)](https://theses.hal.science/tel-00426266), page 97, equation (4.2.9) | The symmetric matrix below the equation requires `−2ûw` in the first component and `+2ûu` in the second. |
| Forced KdV, page 185, Table 1 and following paragraph | The fourth half-spacing is `6.464043219`. A positive unstable-mode count means instability. A zero count means spectral stability in the stated setting. |
| Forced KdV, page 184, compared with equation (2.5) | The far-field law `λ = −(F − 1) − κ²/6` places the Hessian essential spectrum at `λ ⩽ −(F − 1)`. |

## Reproducing the data and interpreting a count

Run `make measure` to regenerate the figures and measurements. Repeating [the manual calculations](docs/measure.jl) and [the tutorial calculations](docs/measure_tutorials.jl) on Julia 1.13.6 with one thread reproduced [the numerical tables](docs/numbers.json) and all 14 [CSV datasets](docs/data/) byte for byte. This comparison applies to the same software and numerical environment.

Refine the initial contour and the spatial mesh independently. A sampled phase increment can hide a whole turn, even when `reliable` is true. For Sturm–Liouville counts, establish monotonicity of the spectral pencil throughout the interval and check the separated Lagrangian boundary conditions. Sampling the derivative alone cannot prove its sign between samples. Finally, extend the domain while holding the step size fixed to check how much the omitted tails change the eigenvalues.
