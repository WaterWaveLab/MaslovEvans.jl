// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#show raw.where(block: true): set par(leading: 0.36em)

= Five progressive tutorials <tutorials>

Each tutorial poses one concrete stability decision and develops it across five runnable acts in a single Julia script: a hand-checkable prediction, a quantitative confrontation with the spatial-ODE solver, a controlled breakdown showing how a plausible shortcut silently fails, a principled recovery verified by assertions, and a boundary or dimensional exercise suited for a real research record. Run the five acts of each tutorial in order within one Julia session, starting a fresh session before switching tutorials. Every script executes identically under both Julia 1.10 and Julia 1.13 and is synchronized directly with the searchable online tutorial pages.

== Tutorial 1: Counting solitary-wave eigenvalues and catching non-monotone operators <tut-maslov-morse>

This tutorial decides whether a difference of homoclinic Maslov indices counts every discrete eigenvalue of a Hamiltonian solitary wave or provides only a lower bound.

=== Act 1: Predict the Pöschl–Teller staircase by hand

For the reflectionless Pöschl–Teller operator @eq-poschl-teller with depth $m = 3$ and threshold parameter $c = 2$, the three discrete eigenvalues are $lambda = -5, 0, 3$ and the normalized Evans function equals @eq-poschl-teller-evans. Because $partial_lambda C = "diag"(1, 0)$ is positive semidefinite, @symplectic-maslov predicts that the homoclinic Maslov index steps monotonically through $0, 1, 2, 3$ across the four spectral intervals while satisfying $"sign"(D(lambda)) = (-1)^(I_"hom")$.

#example("tut_maslov_morse-1")

=== Act 2: Confront exterior algebra with ortho-symplectic QR in six dimensions

Moving to the monotone six-dimensional long-wave–short-wave resonance system of @Chardard2011a at $c = 1$ and $nu = 0.2$, the phase perturbation decouples into a two-dimensional channel while the amplitude and long-wave components form a four-dimensional block. Confirm at a representative spectral point that six-dimensional exterior algebra and ortho-symplectic QR agree on the Maslov index and closely match on the normalized Evans function, and verify exact subsystem additivity $I_"6D" = I_"4D" + I_"2D"$.

#example("tut_maslov_morse-2")

=== Act 3: Break monotonicity on Chardard's counterexample

Switch to the modified non-monotone long-wave–short-wave operator @eq-nonmonotone-lwsw at $c = 1$ and $nu = 0.21$ (@Chardard2009a, Section 4.2), where $partial_lambda C = "diag"(1, -1, 0, 0)$ is indefinite. Sampling $lambda in \{-0.1, 0.1, 0.3\}$ across the spectral gap shows the Maslov staircase dropping from $2$ to $1$ and reversing back to $2$ across distinct Evans zeros, so a naive endpoint difference undercounts the spectrum. Calling `check_monotonicity` catches the indefiniteness immediately.

#example("tut_maslov_morse-3")

=== Act 4: Recover a safe lower bound and locate the discrete zeros

With monotonicity flagged invalid, `count_eigenvalues_maslov` refuses to certify an exact count (`exact = false`) and returns $|I_"hom" (b) - I_"hom" (a)|$ strictly as a lower bound. Pairing the real Evans scan with `evans_zeros` recovers both discrete eigenvalues inside $[-0.1, 0.3]$ (near $0$ and $0.229878$) cleanly without relying on staircase monotonicity.

#example("tut_maslov_morse-4")

#animation("anim_maslov_morse", caption: [Snapshots of the Pöschl–Teller Maslov angle unwinding on the unit circle at $lambda = 1.5$ ($|x| lt.eq.slant 3.5$ of $[-12, 12]$) alongside the monotone staircase and Chardard's non-monotone long-wave–short-wave reversal across $[-0.1, 0.3]$.], width: 100%, placement: none) <fig-anim_maslov_morse>

=== Act 5: Respect spatial decay tails on seventh-order KdV

The Duffy–Parkes seventh-order Korteweg–de Vries mixed solitary wave `kdv7_system(:sech6_sech4)` has wavenumber $k = sqrt(25 / 2159) approx 0.1076$ and tail decay rate $4 k approx 0.4304$. At a short half-domain $L = 18$, the tail amplitude remains $1.53 times 10^(-3)$, shifting the translational zero enough to prevent clean straddling; extending to $L = 90$ reduces the tail below $10^(-16)$ and restores the exact half-integer $I_"hom" (0) = 3/2$.

#example("tut_maslov_morse-5")

== Tutorial 2: Scaling to high dimension with ortho-symplectic QR, periodic waves, and fronts <tut-highdim-qr-fronts>

This tutorial decides how to maintain Lagrangian geometry and accurate winding counts when the phase-space dimension exceeds six, when the wave is spatially periodic, or when distinct far fields form a heteroclinic front.

=== Act 1: Predict the Morse count of a twelve-dimensional coupled ring

In a ring of six coupled reaction–diffusion pulses (`coupled_rd_system`), diagonalizing the graph Laplacian splits the twelve-dimensional Hamiltonian system into six independent Pöschl–Teller channels (@Chardard2011a, Section 7). Counting strictly positive channel eigenvalues predicts the exact homoclinic Maslov index $I_"hom" (0) = n_+ + 1/2$ before running any ODE integration.

#example("tut_highdim_qr_fronts-1")

=== Act 2: Verify automatic QR dispatch and machine-precision isotropy

Because $binom(12, 6) = 924$ exterior coordinates far exceed the $72$ frame entries of $RR^(12 times 6)$, `maslov_index` dispatches automatically to ortho-symplectic discrete QR (`:qr`) with symplectic implicit midpoint stepping. Verify exact agreement with the twelve-dimensional prediction and confirm that the Lagrangian isotropy defect $alpha(Q) = norm(Q^T J Q)_2$ stays near machine precision in accordance with @prop-midpoint-lagrangian.

#example("tut_highdim_qr_fronts-2")

=== Act 3: Trigger symplectic drift and a neutral periodic stall

Replacing the symplectic midpoint integrator with coarse unsubdivided explicit fourth-order Runge–Kutta breaks preservation of the quadratic form $W^T J W = 0$, causing $alpha(Q)$ to grow to $1.30 times 10^(-6)$ (versus $8.1 times 10^(-9)$ under internal subdivision). In parallel, testing a neutral periodic identity map illustrates why `periodic_maslov_index` evolves two independent initial planes so a trivial neutral map cannot falsely claim convergence (noting that in general a stalled iteration flags either non-hyperbolicity or very weak hyperbolicity).

#example("tut_highdim_qr_fronts-3")

=== Act 4: Recover symplectic invariance and trace the periodic-to-solitary limit

Restoring symplectic implicit midpoint or Stiefel Lie-group stepping (`:stiefel_rkmk4`) returns the Lagrangian defect to rounding level across the full domain. On a sequence of increasingly long Korteweg–de Vries cnoidal wavetrains (`kdv_cnoidal_system`), `periodic_to_solitary_limit` tracks the exterior-algebra power method of @periodic-fronts as the wavenumber $2 pi / L -> 0$ and confirms stabilization at the solitary-wave Maslov index.

#example("tut_highdim_qr_fronts-4")

#animation("anim_highdim_qr_fronts", caption: [Key frames comparing Lagrangian isotropy preservation under symplectic implicit midpoint versus unsubdivided explicit Runge–Kutta drift ($|x| lt.eq.slant 45$ of $[-90, 90]$) alongside Souriau subangles crossing integer levels along a heteroclinic front ($|x| lt.eq.slant 4$ of $[-12, 12]$).], width: 100%, placement: none) <fig-anim_highdim_qr_fronts>

=== Act 5: Locate conjugate points along a non-closed heteroclinic front

When the left and right asymptotic matrices differ, the path of unstable Lagrangian planes is no longer closed. Calling `front_maslov_index` and `conjugate_points` transforms to the canonical reference basis, tracks every Souriau subangle $kappa_j (x)$ across integer multiples of $2 pi$, verifies the crossing quadratic form @eq-souriau-crossing-slope, and assembles the Robbin–Salamon relative index of @Robbin1993.

#example("tut_highdim_qr_fronts-5")

== Tutorial 3: Complex Evans contours, continuous orthogonalization, and Kato tracking <tut-viscous-evans-kato>

This tutorial decides how to count and refine unstable eigenvalues of non-Hamiltonian, viscous, or non-self-adjoint waves in the complex spectral plane without introducing spurious branch-cut or eigensolver phase jumps.

=== Act 1: Check the exact integrated viscous Burgers Evans function

Integrating the linearized perturbation around a viscous Burgers shock removes the translational zero at $lambda = 0$ (Zumbrun in @Bressan2011, Section 4.1, p. 133, giving the explicit pre-Kato formula $-2 sqrt(epsilon^2 / 4 + lambda)$ versus the constant Kato-normalized determinant (4.8)), yielding an analytic Evans function free of zeros throughout the closed right half-plane. Verify the negative real samples of `burgers_shock_evans_exact` in both `Float64` and `Double64` alongside a direct `Float64` shooting check at $lambda = 3$.

#example("tut_viscous_evans_kato-1")

=== Act 2: Compare all four continuous-orthogonalization flows against compound matrices

For the four-dimensional good Boussinesq travelling-wave problem of @Humpherys2006a at $s = 0.4$ (unstable) and $s = 0.6$ (stable), evaluate the complex Evans function off the real axis using all four variants of `evans_continuous_orth` (`:drury`, `:davey`, `:bridges_reich`, `:polar`) and confirm agreement with `evans_compound` to high accuracy while monitoring the Stiefel orthogonality defect.

#example("tut_viscous_evans_kato-2")

=== Act 3: Expose Kato phase jumps and finite-domain truncation bias

Disabling analytic Kato transport on the viscous Burgers circle `circle_contour(0.8, 0.4)` destroys basis phase coherence and triggers `reliable = false`. Independently, solving the good Boussinesq root on the classical half-interval $L = 8$ reproduces the tabulated finite-domain value $lambda approx 0.15543141$ (@Ledoux2010, Table 1, p. 1601), revealing a $-4.53 times 10^(-4)$ truncation shift relative to the exact infinite-line eigenvalue $9 sqrt(3) / 100$ of @prop-good-boussinesq-exact.

#example("tut_viscous_evans_kato-3")

=== Act 4: Recover analytic contour winding and the converged infinite-line root

Re-enabling `kato_track_subspace` via @prop-kato-invariance restores reliable basis transport on the Burgers circle, and around `circle_contour(0.16, 0.05)` `evans_contour` certifies local winding number $W = 1$ at $s = 0.4$ and $W = 0$ at $s = 0.6$ with `reliable = true`. Increasing the shooting half-length to $L = 16$ lets `evans_zeros` polish the infinite-line instability to $lambda approx 0.15588457$ (checked further at $L = 24$).

#example("tut_viscous_evans_kato-4")

#animation("anim_viscous_evans_kato", caption: [Key frames of the good Boussinesq complex Evans Nyquist image on `circle_contour(0.16, 0.05)` (124 polar-projection arcs) winding once around the origin at unstable speed $s = 0.4$ and zero times at stable speed $s = 0.6$ under analytic Kato basis tracking.], width: 100%, placement: none) <fig-anim_viscous_evans_kato>

=== Act 5: Exclude right-half-plane instability on a semicircular contour

Wrapping a semicircular contour `semicircle_contour` shifted slightly into the right half-plane confirms zero unstable modes inside that shifted half-disc for the viscous Burgers shock and summarizes the dimensional scaling, contour closure, and step-refinement checks required before certifying spectral stability of a general viscous wave.

#example("tut_viscous_evans_kato-5")

== Tutorial 4: Homoclinic transversality, multi-pulse stability, and extended precision <tut-multipulse-precision>

This tutorial decides whether a homoclinic solitary wave undergoes a pitchfork or coalescence bifurcation along a parameter branch, how oscillatory tails organize multi-pulse instabilities, and when extended precision (`Double64`) is required.

=== Act 1: Predict coupled reaction–diffusion bifurcations from the exact invariant

For the two-coupled reaction–diffusion pulse of @Chardard2015 (Section 7), the exact Lazutkin–Treschev determinant `coupled_rd_transversality_exact` vanishes at $p = -3/2, 0, 5/2$. Evaluate the formula ahead of shooting to predict every sign change of $T(hat(u))$ and the matching parity flip of $(-1)^(I_"hom" (hat(u)) - 1/2)$.

#example("tut_multipulse_precision-1")

=== Act 2: Verify Maslov parity and detect bifurcations in four and six dimensions

Call `verify_maslov_parity` across $p in [-1, 3]$ and confirm quantitative agreement with the unit-volume exact normalization, spatial invariance of $T(hat(u))$ across matching points, and automatic bracketing of both pitchfork candidates in $[-1, 3]$ by `detect_homoclinic_bifurcation`, then repeat the verification on the six-dimensional three-coupled ring.

#example("tut_multipulse_precision-2")

=== Act 3: Expose short-domain zero masking and `Float64` tail limits on Kawahara pulses

For the fifth-order Kawahara solitary wave at $P = -1.5$, oscillatory tails decay slowly enough that a short interval $L = 18$ masks the translational zero (`I_hom = 1.0` instead of `1.5`), while standard `Float64` tail samples drop into the $10^(-17)$ rounding regime where deep residual decay can no longer be resolved.

#example("tut_multipulse_precision-3")

=== Act 4: Verify multi-pulse combinatorics and `Double64` spectral accuracy

Extending the domain to $L = 28$ through $L = 35$ restores $I_"hom" (0) = 1.5$ for the unimodal pulse and checks the conjectured combinatorial law @eq-multipulse-formula (`multipulse_maslov_formula`, @Chardard2009a, p. 69) across the two- and three-pulse trains $2(1)$, $2(2)$, and $3(1, 2)$ built by `kawahara_multipulse_profile`. Computing the profile in `Double64` drives the uniform ODE residual below $10^(-25)$, and `gorshkov_ostrovsky_interaction` evaluates the alternating interaction curvatures at the initial equilibrium gaps.

#example("tut_multipulse_precision-4")

#animation("anim_multipulse_precision", caption: [Key frames tracing the Lazutkin–Treschev invariant crossing zero with Maslov-parity flips across coupling $p$ alongside spatial traversal of the stationary $3(1, 2)$ fifth-order Kawahara wave profile ($|x| lt.eq.slant 20$ of $[-28, 28]$).], width: 100%, placement: none) <fig-anim_multipulse_precision>

=== Act 5: Cross-check the five-dimensional Kawahara spectral Evans operator

Wrap the bimodal wave $2(2)$ (where $n_"even" = 1$ predicts a real instability) into the five-dimensional non-self-adjoint temporal spectral problem `kawahara_spectral_system`, confirm agreement between `evans_compound` and `evans_continuous_orth`, and verify the precision and localization criteria needed before declaring an ultra-weak multi-pulse mode resolved.

#example("tut_multipulse_precision-5")

== Tutorial 5: Kapitula Krein index, edge bifurcations, and forced-KdV topography <tut-krein-edge-topography>

This tutorial combines the Hamiltonian–Krein instability index, uniformizing branch-point continuation, forced-KdV table-top critical lengths, and compact-interval Sturm–Liouville shooting into one decision workflow for waves with symmetries, essential-spectrum thresholds, or submerged obstacles.

=== Act 1: Convert a Maslov Morse count into a Hamiltonian–Krein verdict

Compute the Morse index $n(L_+) = 1$ of the focusing nonlinear Schrödinger solitary wave via `maslov_index` and pass it with two illustrative momentum-charge derivatives ($D = -2$ and $D = +2$) into `hamiltonian_krein_index`. Confirm how @thm-hamiltonian-krein certifies spectral stability ($K_"Ham" = 0$) when $n(D) = 1$ and triggers an odd-parity instability certificate ($K_"Ham" = 1$, $k_r gt.eq.slant 1$) when $n(D) = 0$.

#example("tut_krein_edge_topography-1")

=== Act 2: Track an edge bifurcation across the essential-spectrum threshold

Apply `edge_bifurcation_analysis` to `perturbed_nls_edge_system(1.0, eps)` around the branch point $lambda_"branch" = 1$ ($lambda = 1 - gamma^2$). Verify that the analytic continuation matches the exact Pöschl–Teller slope $gamma'(0) = 1/3$ and cleanly separates genuine bound states ($epsilon > 0$, $"Re"(gamma) > 0$) from unphysical resonances ($epsilon < 0$, $"Re"(gamma) < 0$).

#example("tut_krein_edge_topography-2")

=== Act 3: Catch branch-point non-hyperbolicity and singular charge Hessians

Evaluating a standard Evans shooter directly at $lambda = 1$ throws `MaslovEvansError(:non_hyperbolic)` because the spatial eigenvalues coalesce on the imaginary axis. Simultaneously, passing a singular conserved-charge matrix $D = 0$ into `hamiltonian_krein_index` returns `classification = :singular` instead of falsely certifying stability.

#example("tut_krein_edge_topography-3")

=== Act 4: Map forced-KdV table-top critical lengths and odd-parity instability bands

Call `forced_kdv_critical_lengths(1.2, -0.3, 10)` to compute the first ten critical half-spacings $L_1 (-0.3)$ through $L_(10) (-0.3)$ of @Chardard2011 (Table 1) alongside the exact asymptotic spacing @eq-fkdv-spacing ($Delta L approx 1.43393$), and cross-check two representative windows (one odd-index unstable band and one even-index parity-inconclusive band) directly against `maslov_index` on `forced_kdv_tabletop_system`.

#example("tut_krein_edge_topography-4")

#animation("anim_krein_edge_topography", caption: [Key frames showing the uniformizing edge coordinate $gamma(epsilon)$ emerging linearly across $"Re"(gamma) = 0$ (while $lambda(epsilon) = 1 - gamma(epsilon)^2$ departs quadratically) alongside the forced-KdV two-bump table-top widening across critical obstacle half-spacings $L_k$.], width: 100%, placement: none) <fig-anim_krein_edge_topography>

=== Act 5: Shoot a regular compact-interval Sturm–Liouville problem

Construct a `SturmLiouvilleProblem` with separated Dirichlet boundary frames on $[-12, 12]$ and run `sturm_liouville_eigenvalues` to bracket and polish both whole-line Pöschl–Teller bound states ($lambda = -3$ and $lambda = 0$ at $m = 2$, $c = 1$), closing with the dimensional conversion and verification checklist for bounded and topographic wave domains.

#example("tut_krein_edge_topography-5")
