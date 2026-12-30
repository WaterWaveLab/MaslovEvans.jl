// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Spatial-ODE Evans functions, Maslov indices, and topological stability of nonlinear waves",
  opening: [
    Computing a steady solitary wave, multi-pulse state, front, or viscous shock answers only half of the physical question: before a localized structure can survive in a nonlinear dispersive medium, one must count its unstable point eigenvalues, certify whether homoclinic intersections remain transverse, and test whether discrete modes emerge from the essential spectrum. Below, six-dimensional exterior algebra and ortho-symplectic discrete QR yield matching Maslov staircases and real Evans values on the Duffy–Parkes seventh-order KdV wave of @Chardard2011a (maximum sampled difference #number("heroKdv7Diff")), while polar continuous orthogonalization with Kato tracking encloses the unstable good Boussinesq mode at $s = 0.4$ (#number("heroBoussinesqRoot"), winding #number("heroBoussinesqWinding")).

    #drawing("hero_maslov_evans", placement: none, width: 76%, caption: [Left: seventh-order KdV Maslov staircase and real Evans function comparing exterior algebra on $and.big^3 (RR^6)$ with ortho-symplectic QR (@Chardard2011a). Right: good Boussinesq Evans Nyquist contour around $0.16 + 0.05 e^(i theta)$ winding once around the origin with Kato tracking (@Humpherys2006a).]) <fig-hero_maslov_evans>

    Two pillars unify local spatial-ODE stability across `Float32`, `Float64`, `Double64`, and `BigFloat` on `WaterWaveBase`, `WaveTimeSteppers`, `LinearAlgebra`, and `Random`. Pillar 1 delivers exterior-algebra and ortho-symplectic QR Maslov–Evans counting, periodic power iteration, Souriau fronts, Lazutkin–Treschev transversality, multi-pulse analysis, forced-KdV thresholds, and Sturm–Liouville shooting (@Chardard2006; @Chardard2009a; @Chardard2011; @Chardard2011a; @Chardard2015). Pillar 2 delivers continuous-orthogonalization Evans shooting, Kato tracking, Hamiltonian–Krein indices, and edge bifurcations (@Humpherys2006a; @Ledoux2010; @Kato1995; @Kapitula2002; @Kapitula2013), with full proofs, eight literature corrections, and five tutorials.
  ],
  guide: [
    #v(1.5mm)
    Start with @overview for the shared symplectic sign convention, Pöschl–Teller quick start, notation, and formulations; read @exterior-algebra–@periodic-fronts for sparse compound matrices, homoclinic Maslov indices, ortho-symplectic QR, periodic power iteration, and Souriau fronts, @evans-engines–@krein-edge-topography for continuous-orthogonalization Evans shooting, Kato tracking, Lazutkin–Treschev transversality, Kapitula Krein counts, edge bifurcations, and forced-KdV table-tops, and @tutorials for five worked tutorials.
  ],
)

= Spatial-ODE stability of nonlinear waves <overview>

Every localized, front-like, or periodic wave of a local one-dimensional partial differential equation reduces its linear spectral problem to a first-order spatial ordinary differential equation parameterized by a spectral variable $lambda$,

$ u_x = A(x, lambda) u, quad lim_(x -> plus.minus infinity) A(x, lambda) = A_(plus.minus)(lambda) quad "(whole-line waves)", $ <eq-general-spatial>

on $CC^m$ (with periodic coefficients $A(x + L, lambda) = A(x, lambda)$ for wavetrains of wavelength $L$), or in the canonical Hamiltonian and gradient-flow case on $RR^(2n)$ with skew-symmetric symplectic matrix $J = mat(0, -I_n; I_n, 0)$ and symmetric pencil $C(x, lambda)^T = C(x, lambda)$,

$ J u_x = C(x, lambda) u, quad B(x, lambda) = J^(-1) C(x, lambda), quad lim_(x -> plus.minus infinity) B(x, lambda) = B_(plus.minus)(lambda). $ <eq-hamiltonian-spatial>

Whenever $lambda$ lies outside the essential spectrum $sigma_"ess"$, the asymptotic matrices $A_(plus.minus)(lambda)$ are strictly hyperbolic and split $CC^m$ into an unstable subspace $U_(-infinity)(lambda)$ of dimension $k_-$ (solutions decaying as $x -> -infinity$) and a stable subspace $S_(+infinity)(lambda)$ of dimension $k_+$ (solutions decaying as $x -> +infinity$) satisfying $k_- + k_+ = m$. A point $lambda in.not sigma_"ess"$ belongs to the discrete point spectrum $sigma_p$ if and only if the forward-evolved unstable bundle $U(x, lambda)$ and backward-evolved stable bundle $S(x, lambda)$ intersect nontrivially at $x = 0$. The Evans function $D(lambda)$ measures this intersection analytically, while in the canonical Hamiltonian setting the Lagrangian Grassmannian $Lambda(n)$ endows the path $x mapsto U(x, lambda)$ with an integer topological winding number, the Maslov index $I_"hom" (phi, lambda)$.

== Unified sign conventions

Every routine in `MaslovEvans` adopts one consistent canonical convention across all dimensions, precisions, and benchmarks so that exterior algebra, ortho-symplectic QR, Souriau subangles, Lazutkin–Treschev determinants, and Kapitula Krein counts agree without sign ambiguity. The canonical symplectic matrix is $J = mat(0, -I_n; I_n, 0)$ with $J^T = -J$ and $J^(-1) = -J$, giving the bilinear symplectic two-form

$ Omega(u, v) = u^T J v = sum_(j=1)^n (u_(n+j) v_j - u_j v_(n+j)). $ <eq-symplectic-form>

For a real Lagrangian frame $W = mat(U; V) in RR^(2n times n)$ satisfying $W^T J W = 0$, with associated Plücker $n$-form $hat(U)(x)$ and Hodge-dual linear functional $G(hat(U)(x)) = det(U(x) - i V(x))$ (defined explicitly in @exterior-algebra), the Maslov determinant on the unit circle is

$ e^(i kappa(x)) = (det(U(x) - i V(x))) / (det(U(x) + i V(x))) = (G(hat(U)(x))) / (G(hat(U)(x))^*), $ <eq-maslov-angle>

where the star denotes complex conjugation, and the homoclinic Maslov index of a pulse $phi$ is $I_"hom" (phi, lambda) = (kappa(+infinity) - kappa(-infinity)) / (2 pi)$ (approximated by rounding $(kappa(L) - kappa(-L)) / (2 pi)$ on a resolved finite half-interval $[-L, L]$). Under @eq-symplectic-form and @eq-maslov-angle, whenever $partial_lambda C(x, lambda)$ is positive semidefinite ($L u = lambda u$ with $L = -partial_(x x) + dots.c$) and $I_"hom" -> 0$ as $lambda -> -infinity$, $I_"hom" (phi, lambda)$ steps up by $+1$ across each simple eigenvalue, so for a simple translational kernel at $lambda = 0$ the negative Morse count equals $\# L^- = I_"hom" (phi, 0) - 1/2$ (subtracting half the kernel multiplicity in general). Conversely, whenever $partial_lambda C(x, lambda)$ is negative semidefinite ($C = H'' - lambda M$ as in gradient reaction–diffusion systems) and $I_"hom" -> 0$ as $lambda -> +infinity$, $I_"hom" (phi, lambda)$ steps up by $+1$ as $lambda$ decreases across each eigenvalue, so $\# L^+ = I_"hom" (phi, 0) - 1/2$. Away from the point spectrum the Evans parity law $"sign"(D(lambda)) = (-1)^(I_"hom" (phi, lambda))$ holds identically, and for every transverse homoclinic orbit $hat(u)$ the Souriau Maslov-parity theorem relates $(-1)^(I_"hom" (hat(u)) - 1/2)$ to the sign of the Lazutkin–Treschev invariant $T(hat(u))$ (defined in @transversality-multipulse). We note explicitly in @symplectic-maslov and @transversality-multipulse where published figures in @Chardard2011a and conventions in @Chardard2015 use the opposite winding orientation.

== First Maslov–Evans check on the running example <quickstart>

The reflectionless Pöschl–Teller operator of @Poschl1933 and @Kapitula2013 (Section 9.3.2),

$ L u = -u_(x x) + (c^2 - m(m + 1) "sech"^2 (x)) u = lambda u, $ <eq-poschl-teller>

serves as the running example throughout this manual because every object can be checked by hand in closed form: for integer depth $m gt.eq.slant 1$ and $c > 0$, the essential spectrum is $[c^2, infinity)$, the $m$ discrete eigenvalues are $lambda_j = c^2 - (m - j)^2$ for $j = 0, dots, m - 1$, and with $mu = sqrt(c^2 - lambda)$ the normalized Evans function is

$ D(lambda) = product_(j=1)^m (mu - j) / (mu + j). $ <eq-poschl-teller-evans>

For $m = 3$ and $c = 2$, the three eigenvalues are $lambda = -5, 0, 3$. The short Julia script below evaluates `maslov_index` across all four spectral intervals, matching the exact Maslov staircase $0, 1, 2, 3$, the closed-form Evans values @eq-poschl-teller-evans, and the parity law $"sign"(D(lambda)) = (-1)^(I_"hom")$.

#example("first")

Core spatial-ODE solvers in `MaslovEvans` preserve `Float32`, `Float64`, `Double64`, and `BigFloat` precision using ordered complex Schur–Sylvester splitting (calling LAPACK on `Float32`/`Float64` and a clean-room Francis QR Schur solver on `Double64`/`BigFloat`) paired with `WaveTimeSteppers` and extrapolated midpoint integration; discrete topological counts and half-integer indices are stored as `Int` or `Float64`.

== Shared notation and result contracts

The table below fixes the shared mathematical symbols and physical units used across the manual, online pages, and tutorials.

#notation(key: "maslov")

All solvers return structured named containers (`MaslovResult`, `PeriodicMaslovResult`, `FrontMaslovResult`, `EvansEvaluation`, `KatoBasisPath`, `WindingResult`, `EvansRootResult`, `TransversalityResult`, `KreinIndexVerdict`, `EdgeBifurcationResult`, `MultiPulseDiagnosis`, `ForcedKdVResult`, and `SturmLiouvilleResult`) reporting convergence flags, parity checks, and Stiefel or Lagrangian manifold defects.

== Formulations at a glance

Nine canonical formulations organize the library across both pillars. Complete equations, assumptions, conservation properties, exact checks, and primary literature credits appear in @models.

#models()

#include "exterior_algebra.typ"
#include "symplectic_maslov.typ"
#include "periodic_fronts.typ"
#include "evans_engines.typ"
#include "transversality_multipulse.typ"
#include "krein_edge_topography.typ"
#pagebreak(weak: true)
= Canonical formulations and models <models>

Every spatial-ODE stability formulation implemented and verified in `MaslovEvans` is catalogued below with its governing equations, symbols, assumptions, conservation properties, exact analytical solutions, primary citations, and Julia invocation.

#model("exterior-maslov")
#model("ortho-symplectic-qr")
#model("periodic-maslov-power")
#model("souriau-subangles-fronts")
#model("complex-symplectic-evans")
#model("continuous-orth-kato")
#model("lazutkin-treschev-transversality")
#model("hamiltonian-krein-edge")
#model("forced-kdv-sturm-liouville")
#include "tutorials.typ"
#pagebreak()
= Julia names and sources
#reference()
#pagebreak()
#heading(level: 2, numbering: none, outlined: false)[Sources]
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
