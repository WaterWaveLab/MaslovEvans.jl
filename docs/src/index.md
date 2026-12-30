<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# MaslovEvans.jl

A spatial stability calculation asks which spectral parameters allow a disturbance to decay on both sides of a wave.

For a Hamiltonian pulse the Maslov index follows the rotation of the decaying plane. For a general travelling wave the Evans function vanishes where solutions from opposite ends match. A compact interval replaces decay by two boundary conditions. Choose the spectral convention first. A positive real part means growth for a temporal eigenvalue, while a Hessian eigenvalue measures a direction of curvature.

## Install

Use Julia 1.10 or later. Start Julia in any folder and run these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("maslov"; shared = true)
Pkg.add("MaslovEvans")
```

Start the examples with `julia --project=@maslov`. The runtime dependencies are `WaterWaveBase`, `WaveTimeSteppers`, `LinearAlgebra`, and `Random`.

Tutorials 3 and 4 also use `DoubleFloats`. Add it with `Pkg.add("DoubleFloats")` in the active environment, or run the examples from a checkout with the instantiated `--project=test` environment.

## Check a known spectrum

The Pöschl–Teller well with ``m=3`` and ``c=2`` has eigenvalues ``-5``, ``0`` and ``3``. The four test points below lie in successive gaps. Expect indices zero through three and alternating signs of the real Evans function. See [Poschl1933](@cite) for the potential and [Kapitula2013](@cite) for the spectral background.

[first](@example)

Read `.maslov_index`, `.evans_value` and `.parity_ok` on each [`MaslovResult`](@ref). The field `.monotonicity` defaults to `nothing`. Pass `check_mono = true` to obtain `.monotonicity.status` and `.monotonicity.exact_count_valid`. The sign test samples the pencil. An exact count requires monotonicity over the whole interval and resolved endpoints away from eigenvalues. Inspect `.count`, `.exact` and `.lower_bound` on the result of [`count_eigenvalues_maslov`](@ref).

## Read a real scan and a complex contour

For the seventh-order KdV wave of [Duffy1996](@cite), the two methods of [Chardard2009a](@cite) and [Chardard2011a](@cite) agree on the staircase. The right panel uses continuous orthogonalization [Humpherys2006a](@cite) and projection transport [Kato1995](@cite) for a good Boussinesq wave at ``s=0.4``. One turn around the origin indicates one enclosed zero if the determinant is analytic inside the contour and nonzero on its boundary.

[The left panel compares exterior and QR calculations of the KdV staircase and Evans zeros. The right panel shows the Boussinesq Evans curve winding once around the origin.](@drawing:hero_maslov_evans)

Download the [KdV7 Maslov–Evans scan](@data:hero_kdv7) and [Boussinesq contour data](@data:hero_boussinesq). See [overview](@manual) for the formulations and [tutorials](@manual) for worked calculations.

Use `.winding_number` with `.reliable`, `.min_modulus` and `.max_phase_jump`. Repeat with more initial nodes because even a reliable sampled contour can miss full turns between nodes. The constructors for circles, rectangles and semicircles close the path. The vertical `bromwich_contour` stays open.

The keyword `method` selects the Evans evaluator in [`evans_contour`](@ref). In [`evans_zeros`](@ref) it selects `:secant` or `:muller`, while `evans_method` selects the evaluator. Only Hamiltonian systems accept `:symplectic`. The root finder always returns a vector. For one guess use `only` and check `.root`, `.converged` and `.evans_value`. The Maslov solvers take `steps` over the full interval, while two-sided Evans shooting takes that many steps on each side.

## Choose a tutorial

Start with [eigenvalue counts and a non-monotone pencil](tutorial-maslov-morse.md), then explore [QR, periodic orbits and fronts](tutorial-highdim-qr-fronts.md). Tutorials 3 and 4 cover [viscous shocks and Kato tracking](tutorial-viscous-evans-kato.md) and [multi-pulse transversality and precision](tutorial-multipulse-precision.md). Finish with [the Krein index, spectral edges and topography](tutorial-krein-edge-topography.md).

## Choose a method

Use [exterior algebra and sparse compound kernels](exterior-algebra.md) to build sparse `A^(k)` operators, Plücker–Maslov forms, and Souriau polynomials. Use [symplectic Maslov and ortho-symplectic QR](symplectic-maslov.md) for homoclinic solitary waves in any even dimension, and [periodic power iteration and Souriau fronts](periodic-fronts.md) for periodic wavetrains, heteroclinic fronts, bores, and dark solitons.

For complex, viscous, or general non-Hamiltonian waves, see [Evans engines, continuous orthogonalization, and Kato tracking](evans-continuous-orth.md). For homoclinic transversality, bifurcation candidates, and multi-pulse stability, see [transversality and multi-pulse diagnostics](transversality-multipulse.md). For index theorems and branch-point instabilities, see [Kapitula Krein index and edge bifurcations](krein-edge.md), and for submerged topography and finite-interval problems, see [forced-KdV table-tops and Sturm–Liouville shooting](topography-sturm-liouville.md).

## Formulations and verification

The [model catalogue](models.md) records the governing equations, symbols, units, conservation properties, exact analytical benchmarks, and primary literature credits for all nine formulations. See [models](@manual) for the corresponding chapter.

[models](@models)

## Shared notation

The sign convention is `J = [0 −I; I 0]` and `Ω(u, v) = uᵀ J v`. Scale the state components consistently and supply the units of each spectral parameter. The solvers support `Float32`, `Float64`, `Double64` and `BigFloat`. Standard machine types use LAPACK where available. The homoclinic and front index fields are `Float64` even in extended precision. Periodic indices are integers.

[maslov](@notation)

## Julia help

```@docs
MaslovEvans.MaslovEvans
```
