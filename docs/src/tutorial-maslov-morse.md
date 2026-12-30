<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When does the Maslov staircase count eigenvalues?

Two equal Maslov indices can hide a pair of eigenvalues between them. Run the five examples in order in one Julia session to learn when an endpoint count is exact and how to find the crossings it misses.

From the package directory with the test environment ready, run `julia --startup-file=no --project=test -O0 docs/examples/tut_maslov_morse.jl` for the complete example. The `-O0` option reduces compilation time on the first run.

## Predict the steps from three factors

Consider the well of [Poschl1933](@cite) with ``m=3`` and ``c=2``. The potential is ``4-12/\cosh^2(x)``, so the continuous spectrum starts at four. For ``\lambda<4`` set ``\mu=\sqrt{4-\lambda}``. The reflectionless formula in [Kapitula2013](@cite), page 271, gives the normalized Evans function ``D(\lambda)=\frac{(\mu-1)(\mu-2)(\mu-3)}{(\mu+1)(\mu+2)(\mu+3)}``.

As the spectral parameter increases, the numerator vanishes first at ``\mu=3``, then at two and one. The corresponding levels are ``-5,0,3``. Each level adds one to the index because the spectral weight ``\partial_{\lambda} C`` is positive semidefinite. The Morse index counts strictly negative levels, so the well has Morse index one. The sample points below avoid all three levels.

[tut_maslov_morse-1](@example)

The exact determinant tends to one as ``\lambda\to-\infty``. With this normalization its sign alternates with the parity of the index. See [symplectic-maslov](@manual) for the orientation and [thm-evans-parity](@manual) for the proof.

## Check the count two different ways

The long-wave and short-wave system of [Chardard2011a](@cite), Section 6, splits into a coupled amplitude and long-wave block and a separate phase equation. Take ``c=1`` and ``\nu=0.2``. Changing the phase coordinate to ``s=\sqrt{\nu}x`` gives a scalar well with ``m=c=1``. Compare the same physical interval in both coordinates by multiplying its half-length by ``\sqrt{\nu}`` and dividing the spectral parameter by ``2\nu``.

[tut_maslov_morse-2](@example)

At ``\lambda=0.1`` the coupled block contributes two turns and the phase contributes one. Exterior algebra and ortho-symplectic QR both recover three turns in six dimensions. The relative difference between their Evans values is about ``0.0038``. Agreement on the integer leaves room for numerical error in the determinant.

## Make two crossings cancel

Reverse the long-wave spectral weight in the four-dimensional block and set ``\nu=0.21``. This gives the counterexample in [Chardard2009a](@cite), Section 4.2. The diagonal of ``\partial_{\lambda} C`` is now ``(1,-1,0,0)`` everywhere. The sampled sign check is decisive here because this matrix is constant. See [eq-nonmonotone-lwsw](@manual) for the modified equations.

[tut_maslov_morse-3](@example)

The index falls from two to one and rises to two again. The Evans signs at the endpoints agree, yet the sign at the middle sample is opposite. Continuity forces at least one zero in each of the two open subintervals. The parity check passes at all three samples even though `exact_count_valid` is false.

## Locate the zeros separately

Use [`count_eigenvalues_maslov`](@ref) to report the absolute endpoint difference as a lower bound. Start the secant iteration in [`evans_zeros`](@ref) at the midpoint of each sign change. Check where the iterates finish because the secant method can leave the starting interval. See [evans-engines](@manual) for the determinant used in this search.

[tut_maslov_morse-4](@example)

The lower bound is zero. The two computed roots near zero and ``0.229878`` move by less than ``10^{-6}`` when the spatial mesh is refined. A small residual tests the discretized equation. These two searches alone cannot exclude other roots, especially zeros of even multiplicity.

[The angle traces about two turns across the scalar well at a fixed spectral parameter. Compare the rising staircase of the well with the reversal in the coupled system.](@animation:anim_maslov_morse)

Download the [angle and staircase data](@data:tut1_maslov_morse) to compare neighboring spectral samples. The angle column follows the spatial coordinate at ``\lambda=1.5``. Each staircase has its own spectral grid, with finer sampling near the left edge of the coupled system's gap.

## Move the boundaries before refining the mesh

Translation gives a zero mode of the seventh-order Korteweg–de Vries pulse of [Duffy1996](@cite). Use the mixed profile in [Chardard2011a](@cite), equation (8.12). Its shape contains fourth and sixth powers of ``1/\cosh(kx)`` with ``k=\sqrt{25/2159}``. Hold the nominal spacing at ``\Delta x=0.05`` and move the boundaries from ``\pm 18`` to ``\pm 90``.

[tut_maslov_morse-5](@example)

The short interval cuts the pulse at amplitude ``1.5\times 10^{-3}``. The resulting determinant misses the straddling test at zero. On the longer interval the tail falls below ``10^{-14}`` and the solver averages the two adjacent indices to give ``I_{\mathrm{hom}}(0)=3/2``. The half step records the simple translation mode.

For a new pulse, record the dimensionless coordinate and spectral parameter, the orientation of the spectral weight, the half-length and the mesh spacing. Check the tail, parity away from zeros and the multiplicity returned by straddling. Try an intermediate half-length at the same spacing before changing the mesh. Continue with [QR, periodic waves and fronts](tutorial-highdim-qr-fronts.md) to see how the interpretation changes when the two far fields differ.
