<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Resolving a growing mode in a train of solitary waves

A solitary wave can appear to lose its neutral translation mode when the computational interval cuts through its tail. Learn to recognise that error on one pulse, then use two independent spectral calculations to test whether a pair of pulses really is unstable.

Run the five examples in order in one Julia session. From the package directory, use `julia --startup-file=no --project=test -O0 docs/examples/tut_multipulse_precision.jl`. See [transversality-multipulse](@manual) for the orientation of the tangent spaces and [evans-engines](@manual) for the complex shooting methods.

## Predict where a second neutral mode appears

Start with the coupled reaction–diffusion pulse of [Chardard2015](@cite), Section 7. Both components equal ``1/\cosh^{2}(x)``. Translating them together gives a zero mode for every coupling. Perturbing them in opposite directions shifts the three growth rates ``-3,0,5`` by ``-2p``. Set each shifted rate equal to zero to predict a second neutral mode at ``p=-3/2,0,5/2``.

The Lazutkin–Treschev invariant measures the intersection of the stable and unstable tangent spaces after the common translation direction is removed. In the range ``p>-2`` its sign is the sign of ``p(3+2p)(5-2p)``. Each simple zero flips the parity of the number of positive growth rates. In the package convention this count is ``I_{\mathrm{hom}}(0)-1/2`` away from a crossing.

[tut_multipulse_precision-1](@example)

## Compare signs, magnitudes and Maslov counts

For each sample the exact channel rates put only the translation mode between ``-0.001`` and ``0.001``. Compute the Maslov index at both endpoints and require a unit jump. Averaging the two integers gives the half contribution of a simple zero. The independent count of positive rates checks the direction of the jump.

The phase-space tangent contains the first and second derivatives of the pulse. Pass the actual derivatives to the shooting calculation and choose `:unit` for the exact comparison. This choice fixes the limiting volume of the stable and unstable frames. Changing the length of the tangent would change the magnitude of the invariant.

[tut_multipulse_precision-2](@example)

The five samples bracket the crossings at zero and ``5/2``. The crossing at ``-3/2`` lies outside the scan. The label `:pitchfork` uses the supplied symmetry and identifies a candidate. Establishing a pitchfork also requires following the bifurcating solutions. The three-component ring checks the same normalization against the decoupled channels in [Chardard2011a](@cite) and [Chardard2015](@cite).

## Separate a short interval from a precision limit

The scaled profile equation for the solitary waves of [Kawahara1972](@cite) is ``\phi_{xxxx}-P\phi_{xx}+\phi-\phi^{2}=0`` at unit speed. With ``P=-1.5`` the tail oscillates as it decays. Translation gives a simple zero of the single-pulse Hessian. Its half contribution should raise the index from one to one and a half.

First keep the Fourier profile fixed and stop the spatial integration at ``L=18``. The boundary amplitude still exceeds ``10^{-3}`` and the solver finds no jump across zero. The flag `straddled = false` warns that the expected half contribution is missing.

[tut_multipulse_precision-3](@example)

The second experiment fixes the profile half-length at thirty and samples the differential equation at six tail points in each precision. The cancellation between terms limits the accuracy of the residual in `Float64`. Computing the coefficients and derivatives in `Double64` lowers that floor. Converting the final residual to `Float64` only for printing leaves both tests in their original precision.

## Recover the translation mode and test the gap rule

Extend the integration to ``L=28`` and then ``L=35`` at fixed step size. The recovered half-step measures the translation mode. The Fourier residual below ``10^{-25}`` checks a different property, namely how closely the periodic approximation solves the profile equation. It does not measure the influence of the periodic copies.

In the train ``3(1,2)`` the leading number counts pulses. Each integer in parentheses selects a successive stationary separation of the overlap potential. The conjecture in Section 3.5 of [Chardard2009a](@cite) predicts
``I_{\mathrm{hom}}(0)-1/2=1+n_{\mathrm{even}}+2n_{\mathrm{odd}}``.
Here the two counts refer to even and odd gap codes. The three predictions for ``2(1),2(2),3(1,2)`` are therefore ``3.5,2.5,4.5``.

[tut_multipulse_precision-4](@example)

[The invariant changes sign as the coupling passes through a neutral mode. The three-pulse profile shows two different gaps.](@animation:anim_multipulse_precision)

[Download the coupling scan, parity and three-pulse profile](@data:tut4_multipulse_lt)

The download uses the published two-component normalization for the invariant. Its zeros and signs coincide with those of the unit-volume calculation. The coupling and spatial position are independent coordinates in the file.

For the three trains the observed unit jumps agree with the predicted indices. Unlike the reaction–diffusion example, these profiles have no exact channel rates to check the width of the spectral interval. Narrow it when another eigenvalue approaches zero.

The interaction calculation follows the particle description of Ostrovsky and Gorshkov in Section 4.5 of their chapter in [Christiansen2000](@cite). Use distances between the initial centres, since the integers label gaps and have no length units. The first curvature is positive and the second is negative on both quadrature grids. Inferring stability from a curvature also requires the effective mass and a sufficiently accurate equilibrium separation.

## Locate the growing mode of the two-pulse wave

The train ``2(2)`` has one even gap. With one symmetry constraint the gap rule predicts one positive real eigenvalue. To test the prediction, switch from the four-dimensional Hessian problem to the five-dimensional temporal equation ``\partial_x L u=\lambda u`` in Section 3.6 of [Chardard2009a](@cite). Here ``L`` denotes the Hessian operator. The keyword `L` in the code specifies a shooting half-length.

[tut_multipulse_precision-5](@example)

Reflection to ``\xi=-x`` gives two growing and three decaying spatial modes for ``\mathrm{Re}\,\lambda>0``. The time convention ``\exp(\lambda t)`` makes a positive real root a growing mode. The determinant changes sign between ``0.16`` and ``0.20``. Both methods locate a root near ``0.1972523`` in scaled inverse time. This confirms a real instability for this train. Counting every unstable mode would require a contour enclosing the rest of the spectrum of interest.

Before accepting a weaker mode, vary the profile interval, Fourier resolution, shooting interval and step size separately. Record the working precision, check the translation mode, and compare the change in growth rate with its distance from the imaginary axis.
