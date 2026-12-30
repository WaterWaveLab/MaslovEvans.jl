<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Periodic power iteration and Souriau fronts

A periodic wave asks how far a plane rotates in one period, while a front asks where it meets a fixed reference plane.

The periodic method follows [Chardard2006](@cite) and [Chardard2007](@cite). The relative crossing calculation follows [Chardard2009a](@cite), Section 2.4.4, and [Chardard2011a](@cite), Section 10. See [periodic-fronts](@manual) and the [QR and fronts tutorial](tutorial-highdim-qr-fronts.md).

## Distinguish slow convergence from a neutral mode

The function [`periodic_maslov_index`](@ref) advances two independent initial planes over successive periods. A hyperbolic system with weakest unstable Floquet multiplier ``\mu_1`` typically contracts the error by ``\lvert\mu_1\rvert^{-2}`` per period. As the multiplier approaches the unit circle, this factor approaches one.

When `.converged` is false, the returned winding remains unverified. A stall can reflect non-hyperbolicity or a small multiplier gap. Increase `max_periods`, then refine `steps_per_period` and compare `.collinearity_residual`. At ``\lambda=0`` supply the known periodic tangent as `seed_tangent` if translation creates a neutral pair. The seeded rate ``\lvert\mu_2\rvert^{-1}`` assumes ``n>1`` and transverse hyperbolicity. The numerical flag `.hyperbolic` remains false for the seeded neutral orbit even if the index converges.

The field `.converged_limit` from [`periodic_to_solitary_limit`](@ref) records a finite plateau when the last two computations converge to the same index. Check additional periods and the solitary problem separately before inferring a limit.

## Locate regular crossings on a front

Start with `sys = poschl_teller_system(2; c = 1.0)` and `r = conjugate_points(sys, 0.5; L = 12.0, steps = 600)`. The function [`conjugate_points`](@ref) uses the right stable plane as its default reference. Read the rows of `r.subangle_paths` against `r.x_grid` and compare `r.conjugate_points` on a finer mesh.

Express the reference plane as `[I; 0]`, the moving frame as `W = [U; V]` and the pencil in the same symplectic coordinates. The square Souriau matrix is ``Q_S=(U-iV)(U+iV)^{-1}``. At a simple crossing choose a real unit vector with ``Q_S v=v``. The coefficients ``w=(U+iV)^{-1}v`` give `W*w = [v; 0]`, so the subangle speed is ``2(Ww)^T C(Ww)``.

For a simultaneous crossing use the signature of the form restricted to the intersection. Each branch contributes one signed record, with half weight at an endpoint as in [Robbin1993](@cite) and [Chardard2009a](@cite), Definition 9. The result of [`front_maslov_index`](@ref) requires isolated, regular crossings resolved by the spatial mesh.

## Periodic and front Maslov solvers

```@docs
PeriodicMaslovResult
SubangleCrossing
FrontMaslovResult
periodic_maslov_index
periodic_to_solitary_limit
conjugate_points
front_maslov_index
kdv_cnoidal_system
```
