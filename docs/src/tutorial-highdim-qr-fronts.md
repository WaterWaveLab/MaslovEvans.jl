<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Testing QR on coupled pulses, periodic waves and fronts

A frame can have orthonormal columns while the plane they span has lost its Lagrangian geometry. Run the five examples in one Julia session to catch this error, test convergence over a period and count signed crossings along a front.

From the package directory with the test environment ready, run `julia --startup-file=no --project=test -O0 docs/examples/tut_highdim_qr_fronts.jl` for the complete example. The `-O0` option reduces compilation time on the first run.

## Predict the Morse index of a ring

Connect six identical reaction–diffusion pulses in a ring with edge weight ``p=1/8``. In the convention of [Chardard2011a](@cite), Section 7, the spectral parameter is a temporal growth rate. Positive rates correspond to negative eigenvalues of the energy Hessian.

For a ring, the two neighbors of Fourier mode ``j`` contribute the Laplacian shift ``g_j=2p(1-\cos(2\pi j/6))``. The six shifts, sorted with multiplicity, are ``(0,1,1,3,3,4)/8``. Subtract each shift from the three scalar rates ``(-3,0,5)``. Every channel retains one positive rate, and only the uniform mode retains the zero due to translation. Check this hand calculation against [`coupled_rd_eigenvalues`](@ref) before integrating.

[tut_highdim_qr_fronts-1](@example)

## Follow six columns in twelve dimensions

An exterior representation needs 924 coordinates here. A frame of size ``12\times 6`` needs only 72 entries. The automatic method therefore uses the ortho-symplectic QR iteration of [Chardard2011a](@cite), Section 9. As the growth rate decreases through zero, the count rises from six to seven. Straddling the simple zero gives their average.

[tut_highdim_qr_fronts-2](@example)

The predicted value is ``I_{\mathrm{hom}}(0)=6+1/2``. The check on ``\alpha(Q)=\lVert Q^T J Q\rVert_2`` tests whether the symplectic pairing vanishes on the computed plane. See [symplectic-maslov](@manual) for the frame update and the sign convention.

## Break two plausible shortcuts

For the next comparison use the six-dimensional seventh-order Korteweg–de Vries pulse from [Chardard2011a](@cite), Section 8, at ``\lambda=-0.05``. Keep the QR factorization and start with coarse explicit Runge–Kutta steps. The matrix ``Q^T Q`` stays close to the identity. Can the same frame have an appreciable symplectic defect?

A second shortcut arises on a periodic wave. The power iteration of [Chardard2006](@cite) looks for an attracting plane after repeated periods. When the coefficient matrix vanishes, every line returns to itself after one period. Start from two different lines and test whether they approach one another.

[tut_highdim_qr_fronts-3](@example)

The orthogonality defect is about ``10^{-15}`` while the Lagrangian defect reaches ``8\times 10^{-9}``. Changing the basis by QR preserves the plane, including any error in that plane. On the identity map the two lines stay apart, so the solver correctly declines to report convergence. On an unknown wave a stalled iteration can also mean that the attraction is too weak for the chosen number of periods.

## Restore the geometry and lengthen the wave

Repeat the pulse calculation on the same mesh with implicit midpoint and the symplectic Stiefel integrator. Midpoint preserves the symplectic pairing in exact arithmetic, as shown in [prop-midpoint-lagrangian](@manual). Both methods should recover a defect near roundoff. Estimating the error in the Evans value still requires mesh refinement.

For a separate periodic test, take the cnoidal waves of [Korteweg1895](@cite) in the normalization ``2m\,\mathrm{cn}^2(x,m)``. Increase the elliptic parameter toward one. Each wave has period ``P=2K(m)`` and wavenumber ``2\pi/P``. The limiting solitary wave has the scalar potential ``4-12/\cosh^2(x)`` from the [first tutorial](tutorial-maslov-morse.md). At ``\lambda=-0.5`` exactly one level lies below the test value.

[tut_highdim_qr_fronts-4](@example)

The four periodic indices agree with the solitary prediction. The field `converged_limit` checks agreement of the last two converged computations. A finite sequence cannot establish the limit by itself. See [periodic-fronts](@manual) for the role of the Floquet multipliers.

[Compare the symplectic defects of midpoint and explicit Runge–Kutta stepping. Follow the two Souriau subangles through the levels that mark intersections with the reference plane.](@animation:anim_highdim_qr_fronts)

Download the [QR and front measurements](@data:tut2_qr_fronts) to inspect the defects and crossings. The pulse data use 600 uniform steps without subdivision, so the explicit defect reaches ``1.3\times 10^{-6}``. The solver above subdivides steps to resolve the angle, which also reduces the drift. The front has its own grid. Its two angle columns give turns, so a crossing occurs at an integer level.

## Count crossings along an open front

Place two wells at ``x=-1`` and ``x=1`` in coordinates ``(u,v,u',v')``. Tilt them in opposite directions with a hyperbolic tangent. The first two diagonal entries of the Hamiltonian matrix approach ``(\lambda-3/4,\lambda-5/4)`` on the left and exchange values on the right. Start at the left unstable plane, choose the right stable plane as the reference and move in the direction of increasing ``x``.

The channels are independent, so each crossing has a direct check. At ``\lambda=1/2`` write ``a`` for the negative of the right limiting entry of the channel. Its stable direction is ``(1,-\sqrt{a})`` in displacement and derivative coordinates. For a unit vector ``w`` in that direction the crossing slope equals ``2w^T C w`` by [eq-souriau-crossing-slope](@manual). The last assertion compares that formula with the slope at every crossing of a multiple of ``2\pi``.

[tut_highdim_qr_fronts-5](@example)

The first branch crosses twice and the second crosses once. All three crossings are interior and positive, so the relative index of [Robbin1993](@cite) is three. The subangle construction follows [Chardard2011a](@cite), Section 10. Rounding the total angle change of an open path would discard the position of the endpoints relative to the reference.

When repeating the test, record the dimensionless spatial coordinate, the meaning of the spectral parameter, the ordering of the state and the reference plane. Measure subangles in radians and wavenumbers in radians per unit length. Check both frame defects and the periodic convergence flag where applicable. Halve the mesh spacing and compare crossing locations, multiplicities and signs.
