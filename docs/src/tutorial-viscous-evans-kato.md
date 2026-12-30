<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Counting growing modes with Evans contours and Kato transport

A turn around the origin in an Evans plot can signal an unstable wave or a change of phase in the basis used for shooting. Use a viscous Burgers shock to tell the two apart, then locate the growing mode of a good Boussinesq wave and measure how much its growth rate depends on the computational interval.

Run the five examples in order in one Julia session. From the package directory, the command `julia --startup-file=no --project=test -O0 docs/examples/tut_viscous_evans_kato.jl` runs them together. See [evans-engines](@manual) for the projection and determinant conventions.

## Predict the determinant of an integrated shock

A rigid displacement of a shock gives a neutral perturbation. Its spatial integral has different limits at the two ends, so the integrated problem excludes this displacement from the decaying solutions. Zumbrun explains the change of variables in Section 4.1 of [Bressan2011](@cite).

Choose end velocities ``2`` and ``-2`` and viscosity ``\nu=1``. The left and right solutions are ``w_{\pm}(x)=\exp(\pm\mu x)/\cosh(x)`` with ``\mu=\sqrt{1+\lambda}`` on the branch with positive real part. At the matching point their values are both one and their derivatives are ``\mu`` and ``-\mu``. Taking the left column first gives ``D(\lambda)=-2\mu``, hence ``D(0)=-2`` and ``D(3)=-4``. The entire image of the test circle lies to the left of the origin and has zero winding.

Check the differential equation and the exact determinant in both precisions. For the shooting check at ``\lambda=3``, the factor two in each initial column comes from the exponential tails of ``1/\cosh(x)``. Use the exact continuation at zero because a far-field spatial exponent vanishes there.

[tut_viscous_evans_kato-1](@example)

## Compare two ways to evolve a plane

The good Boussinesq problem has four spatial unknowns. At each end a two-dimensional plane of decaying solutions must reach the matching point. The compound method propagates its oriented area directly. Continuous orthogonalization propagates a frame and records the missing volume separately. The four implementations follow the comparisons in [Humpherys2006a](@cite) and [Ledoux2010](@cite).

Choose ``\lambda=0.25+0.1i`` so the comparison tests both phase and magnitude away from a zero. The two limiting matrices agree for each solitary wave, so both methods use unit far-field normalization. Require a relative difference below ``10^{-5}`` and a frame orthogonality defect below ``10^{-7}`` at each speed.

[tut_viscous_evans_kato-2](@example)

## Isolate a false turn and a displaced root

The shock has different limiting matrices on its two sides. An eigensolver may return equally valid bases with unrelated phases at consecutive contour points. Hold the nodes fixed and disable refinement to expose the resulting jump. An unreliable winding carries no spectral information. The size of the jump can depend on the eigensolver.

Transporting the same initial basis along the path of spectral projections fixes its phase convention. The transformation in Section II.4.2 of [Kato1995](@cite) underlies the Evans construction in [Humpherys2006a](@cite). Check separately that the projected frame stays in its subspace and that it returns to its initial value on this loop.

A second error survives smooth transport. Move the Boussinesq shooting boundaries from ``\pm 8`` to ``\pm 16`` while holding the mesh spacing at ``1/64``. The shorter interval reproduces the benchmark of [Humpherys2006a](@cite), tabulated in [Ledoux2010](@cite). The root moves by about ``4.5\times 10^{-4}`` even though the secant iteration converges on both intervals.

[tut_viscous_evans_kato-3](@example)

## Count the roots and check the growth rate

Follow a counterclockwise circle of radius ``0.05`` centred at ``0.16``. The argument principle counts zeros inside the circle with multiplicity when the determinant is analytic inside and nonzero on the path. The slow wave gives one turn and the fast wave gives none. The latter count concerns only this disc.

[tut_viscous_evans_kato-4](@example)

[The slow Boussinesq wave traces one turn around the origin while the faster wave traces none.](@animation:anim_viscous_evans_kato)

[Download the Boussinesq contour and Evans values](@data:tut3_boussinesq_kato)

The download uses the polar variant on a finer circle. To check the plot, form the ratios of successive complex Evans values, sum their principal arguments and divide by ``2\pi``. A constant change of phase in the initial basis cancels in every ratio.

The root near ``0.1558845`` persists when the step size is halved and when the boundaries move farther out. Comparing these changes separately gives a numerical estimate of the infinite-line growth rate. A small residual from the root finder alone measures neither error.

## Test the boundary of a stability claim

Close a unit semicircle along ``\mathrm{Re}\,\lambda=0.05`` to avoid the neutral spatial exponent at the origin. The zero winding excludes growing modes inside the sampled half-disc. For this shock the exact square root also excludes zeros throughout ``\mathrm{Re}\,\lambda\geqslant 0``. A finite contour alone leaves the strip next to the imaginary axis and the exterior of the disc untested.

[tut_viscous_evans_kato-5](@example)

For dimensional data set ``k=(u_{\mathrm{left}}-u_{\mathrm{right}})/(4\nu)``. The length unit is ``1/k`` and the time unit is ``1/(\nu k^{2})``, so multiply the scaled growth rate by ``\nu k^{2}`` to obtain inverse time. Record the orientation, endpoint closure, smallest sampled modulus and largest phase jump in radians. Repeat with more nodes and a longer spatial interval before interpreting a count close to the boundary.
