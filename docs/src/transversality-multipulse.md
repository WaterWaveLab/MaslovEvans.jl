<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Homoclinic transversality and multi-pulse stability

Translation already gives a neutral direction for a solitary wave. The Lazutkin–Treschev determinant tests whether the stable and unstable tangent spaces share another direction.

Complete the translation vector with complementary decaying solutions on each side. Their symplectic pairings give ``T(\hat{u})=\mathrm{det}[\Omega(a_i^{-},a_j^{+})]``. The Hamiltonian flow preserves these pairings. See [Chardard2015](@cite), Theorems 6.4 and 11.1, [transversality-multipulse](@manual) and the [multi-pulse and precision tutorial](tutorial-multipulse-precision.md).

## Match the tangent and normalization

For the two-component reaction–diffusion pulse set `sys = coupled_rd_system([1.0])`. The phase-space tangent includes the first and second derivatives of both components. Define `u_hat_x(x) = -2sech(x)^2 .* [tanh(x), tanh(x), 1 - 3tanh(x)^2, 1 - 3tanh(x)^2]` and run `r = verify_maslov_parity(sys, u_hat_x)`. Compare `r.invariant_T` with `coupled_rd_transversality_exact(1.0; normalization = :unit)`. The published normalization has the same zeros at ``p=-3/2``, ``0`` and ``5/2`` but a different magnitude.

The order of the symplectic arguments fixes the sign in ``D'(0)=\pm T(\hat{u})\int\langle\hat{u}_x,M\hat{u}_x\rangle\,dx``. The field `.evans_slope_D0` from [`lazutkin_treschev`](@ref) uses the minus sign. Inspect `.x_invariance_defect` as the shooting mesh is refined. For a simple translational intersection [`verify_maslov_parity`](@ref) tests ``(-1)^{I_{\mathrm{hom}}-1/2}=\mathrm{sign}(T)`` with the package orientation.

The function [`detect_homoclinic_bifurcation`](@ref) brackets candidates where the determinant changes sign and the index jumps by one. A sign scan can miss a tangential zero. Continue the nearby solutions before identifying a pitchfork or coalescence.

## Test the pulse rule against the temporal spectrum

For Kawahara trains [`multipulse_maslov_formula`](@ref) evaluates the conjecture in [Chardard2009a](@cite), page 69, equation (3.5.17). The prediction ``I_{\mathrm{hom}}=3/2+n_{\mathrm{even}}+2n_{\mathrm{odd}}`` agrees with measured indices ``3.5``, ``2.5`` and ``4.5`` for ``2(1)``, ``2(2)`` and ``3(1,2)``. The counts describe integer gap codes. The interaction calculation [`gorshkov_ostrovsky_interaction`](@ref) uses actual distances and an effective mass, as in [Gorshkov1981](@cite) and the chapter by Ostrovsky and Gorshkov in [Christiansen2000](@cite), Section 4.5.

Construct [`kawahara_solitary_profile`](@ref) or [`kawahara_multipulse_profile`](@ref) at the intended precision. Refine the profile domain and the shooting interval independently. For ``2(2)`` at ``P=-1.5`` the five-dimensional temporal problem gives a real unstable root near ``0.1972523``. The numerical observation of a weak quartet for ``2(1)`` near ``P\approx-0.666`` in [Chardard2009a](@cite), pages 77 to 78, illustrates why a real-root prediction alone cannot exclude oscillatory growth.

## Transversality and multi-pulse diagnostics

```@docs
TransversalityResult
HomoclinicBifurcationEvent
MultiPulseDiagnosis
lazutkin_treschev
verify_maslov_parity
detect_homoclinic_bifurcation
multipulse_maslov_formula
gorshkov_ostrovsky_interaction
```

## Coupled reaction–diffusion and Kawahara benchmarks

```@docs
coupled_rd_system
coupled_rd_eigenvalues
coupled_rd_transversality_exact
kawahara_solitary_profile
kawahara_multipulse_profile
kawahara_hamiltonian_system
kawahara_spectral_system
```
