<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# From a negative direction to an unstable wave

Learn when a negative direction forces a growing mode, how to distinguish a bound state from a resonance and where a widening forced wave first becomes unstable.

Run the five examples in order in one Julia session. Each tests a prediction before the next calculation uses it. See [krein-edge-topography](@manual) for the index theorem and the choice of spectral coordinate.

## Count the constrained directions

The amplitude operator of the focusing cubic nonlinear Schrödinger soliton at unit frequency has potential ``1-6/\cosh^2(x)``. Its two bound states have eigenvalues ``-3`` and zero. The translation mode contributes half a turn to the Maslov index at zero. Subtracting that half leaves one negative direction. The phase operator contributes none.

The Hamiltonian–Krein theorem of [Kapitula2004b](@cite) and [Kapitula2013](@cite) subtracts the number of negative eigenvalues of the constraint matrix from the Morse count. Compare two scalar constraints in this reduced problem. A negative constraint removes the single direction and gives index zero, consistent with spectral stability. The positive comparison leaves index one, which forces a positive real growth rate under the theorem's hypotheses. The two choices illustrate a sign test on the constraint, with the solitary wave held fixed.

[tut_krein_edge_topography-1](@example)

## Follow the tail through zero

Now take the shallower scalar well with potential ``1-(2+\epsilon)/\cosh^2(x)``. The spectrum of extended waves starts at ``\lambda=1``. Write ``\lambda=1-\gamma^2`` and follow the spatial tail ``\exp(-\gamma x)`` at positive infinity. The sign of the decay exponent distinguishes two solutions that a plot of the spectral parameter alone would confuse.

The depth relation ``m(m+1)=2+\epsilon`` gives ``\gamma=m-1=(\sqrt{9+4\epsilon}-3)/2``. Predict a slope of one third at zero. The positive side gives a square-integrable state. The negative side gives a resonance on the continued sheet. Compare both predictions with the numerical continuation of the Evans determinant, following [Kapitula2002](@cite) and [Kapitula2013](@cite).

[tut_krein_edge_topography-2](@example)

## Recognise two failures

Try direct Evans shooting at the threshold. The two spatial rates coincide at zero, so the far field has no decaying and growing splitting. The error identifies the failed assumption. A separate failure occurs when the constraint vanishes. The index theorem requires an invertible constraint matrix, and the returned classification `:singular` leaves stability undecided.

[tut_krein_edge_topography-3](@example)

## Recover the edge and find the first unstable window

Evaluate the continued determinant at zero decay exponent to recover the threshold resonance. Next consider the forced Korteweg–de Vries wave of [Chardard2011](@cite), Section 6. Here the parameter is the half-spacing ``L`` between the two transitions of the plateau. Each additional half oscillation on its nearly flat interior raises the positive count by one. The full width grows by twice the change in half-spacing, so the limiting increment at ``F=1.2`` is ``\pi/(2\sqrt{1.2})``.

The script compares all ten thresholds with Table 1. The fourth is the only difference larger than `0.00005`. Refined shooting gives `6.46404` where the table prints `6.46378`. Check the sign convention independently by evaluating the full Maslov index between consecutive thresholds. The odd count at ``L=3`` forces instability. The even count at ``L=4.4`` leaves that question open.

[tut_krein_edge_topography-4](@example)

[The signed decay rate crosses zero as the potential deepens. The forced wave in the second panel widens past successive critical half-spacings in a separate parameter sweep.](@animation:anim_krein_edge_topography)

Download the [edge roots, forced wave profiles and rotation counts](@data:tut5_krein_edge_fkdv) to compare the two sweeps.

## Check the boundary conditions and units

Return to the original amplitude operator and impose zero displacement at both ends of the interval ``[-12,12]``. Each boundary frame spans the derivative axis in the state ``(u,u')``. The rotation count brackets the roots of the shooting determinant as in Appendix G of [Chardard2009a](@cite). Expect a small truncation error because the whole-line bound states still have tails at the endpoints.

[tut_krein_edge_topography-5](@example)

Before applying the test to another wave, check the length scale, spectral sign and boundary frames. The examples use dimensionless coordinates. The decay exponent and the plateau steepness have units of inverse scaled length. The Froude number is dimensionless. The Schrödinger eigenvalue measures energy in inverse squared length, while a positive real eigenvalue of the Hamiltonian evolution measures temporal growth. Count the translation mode only once and specify whether the reported length is the half-spacing or the full width.
