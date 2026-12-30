// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Complex, symplectified, and continuous-orthogonalization Evans functions <evans-engines>

When a travelling wave arises in a non-Hamiltonian, viscous, damped, or non-self-adjoint equation such as the good Boussinesq equation, viscous Burgers shocks, or the fifth-order Kawahara spectral operator $partial_x L$, the discrete spectrum need not lie on the real axis and the Lagrangian Grassmannian structure is absent. Locating unstable eigenvalues then relies on an analytic Evans function $D(lambda)$ defined on every connected component of $CC without sigma_"ess"$, combined with argument-principle contour winding numbers and high-precision complex root finding. This chapter derives all three Evans engines in `MaslovEvans` (compound matrix, symplectified Gram determinant, and Humpherys–Zumbrun continuous orthogonalization), proves the polar-coordinate Abel identity and Kato analytic eigenprojection invariance, and verifies them on the good Boussinesq and viscous Burgers benchmarks.

== Complex compound-matrix and symplectified Evans functions

Consider the first-order system $u_x = A(x, lambda) u$ on $CC^m$ with hyperbolic limits $A_(plus.minus)(lambda) = lim_(x -> plus.minus infinity) A(x, lambda)$ satisfying $dim E^u (A_- (lambda)) = k_-$ and $dim E^s (A_+ (lambda)) = k_+$ with $k_- + k_+ = m$. Let $sigma_+ (lambda) = sum_(j=1)^(k_-) mu_j^+ (lambda)$ be the trace of $A_- (lambda)$ restricted to $E^u (A_- (lambda))$ and $sigma_- (lambda) = sum_(j=1)^(k_+) mu_j^- (lambda)$ be the trace of $A_+ (lambda)$ restricted to $E^s (A_+ (lambda))$. Integrating the rescaled compound equations (@Allen2002; @Bridges2002; @Chardard2009a, Section 3.6)
$ hat(U)_x &= (A^((k_-)) (x, lambda) - sigma_+ (lambda) I) hat(U) quad "on" [-L, 0], \
hat(S)_x &= (A^((k_+)) (x, lambda) - sigma_- (lambda) I) hat(S) quad "on" [0, L], $ <eq-complex-compound-ode>
from analytic asymptotic eigenvectors $zeta^+ (lambda) in and.big^(k_-) (CC^m)$ and $zeta^- (lambda) in and.big^(k_+) (CC^m)$ yields the complex Evans function via the exterior pairing at the matching point $x = 0$:
$ E(lambda) "vol" = hat(S)(0, lambda) and hat(U)(0, lambda) $ <eq-complex-compound-evans>
(`evans_compound`). When the system is Hamiltonian on $RR^(2n)$ with canonical $J = mat(0, -I_n; I_n, 0)$ and $U = "span"\{u_1^-, dots, u_n^-\}$, $S = "span"\{u_1^+, dots, u_n^+\}$ are Lagrangian subspaces, @Chardard2015 (Section 5 and Section 8.1) proved that the exterior-wedge remainder $Upsilon$ collapses identically, giving $det[S, U] = det[Omega(u_i^-, u_j^+)]$ and $det[U, S] = (-1)^n det[Omega(u_i^-, u_j^+)]$ in terms of the $n times n$ symplectified Gram determinant
$ D_"symp" (lambda) = det [Omega(u_i^- (0, lambda), u_j^+ (0, lambda))]_(i, j = 1)^n $ <eq-symplectified-evans>
(`evans_symplectic`); for homoclinic waves with equal end limits, the default free-space normalization divides out the constant orientation sign, whereas custom or Kato-tracked frames require a single consistent column order.

== Humpherys–Zumbrun continuous orthogonalization on the Stiefel manifold

Because $binom(m, k_-)$ grows combinatorially with $m$, `evans_continuous_orth` implements the polar-coordinate continuous-orthogonalization shooting method of @Drury1980, @Davey1983, @Humpherys2006a, and @Ledoux2010. Factor a $m times k$ fundamental frame $W(x, lambda)$ spanning the evolving subspace as $W = Q alpha$, where $Q(x, lambda) in CC^(m times k)$ has orthonormal columns ($Q^* Q = I_k$) and $alpha(x, lambda) in "GL"_k (CC)$ carries the complex amplitude and phase.

#theorem[Let $W(x) in CC^(m times k)$ solve $W_x = A(x, lambda) W$ with full column rank, and impose the minimum-arc-length Stiefel gauge $Q^* Q_x = 0$ on the polar factorization $W = Q alpha$ with $Q^* Q = I_k$. Then $(Q, alpha)$ satisfies the coupled polar system (@Humpherys2006a, equations (8)–(12))
$ Q_x = (I - Q Q^*) A Q, quad alpha_x = (Q^* A Q) alpha, $ <eq-drury-flow>
and the rescaled complex determinant $tilde(gamma)(x) = det(alpha(x)) exp(-sigma_(plus.minus)(lambda) x)$, where $sigma_(plus.minus)(lambda) = "tr"(Q_0^* A_(plus.minus)(lambda) Q_0)$ is the fixed asymptotic eigenvalue sum, satisfies the scalar radial equation (@Humpherys2006a, equation (31))
$ (d) / (d x) (log tilde(gamma)) = "tr"(Q(x)^* A(x, lambda) Q(x)) - sigma_(plus.minus)(lambda). $ <eq-radial-log-ode>
Moreover, along any exact solution of $Q_x = (I - Q Q^*) A Q$, the orthonormality invariant $Q^* Q = I_k$ is preserved identically.] <thm-drury-polar>

#proof[
  *Derivation of the angular and radial flows.* Differentiating $W = Q alpha$ and equating with $W_x = A W = A Q alpha$ gives $Q_x alpha + Q alpha_x = A Q alpha$. Left-multiplying by $Q^*$ and applying both $Q^* Q = I_k$ and the gauge condition $Q^* Q_x = 0$ yields $alpha_x = (Q^* A Q) alpha$. Substituting $Q alpha_x = Q Q^* A Q alpha$ back into $Q_x alpha + Q alpha_x = A Q alpha$ and right-multiplying by $alpha^(-1)$ gives $Q_x = (I - Q Q^*) A Q$, proving @eq-drury-flow.

  *Logarithmic Abel identity.* Applying Jacobi's formula $(d / d x) log det(alpha) = "tr"(alpha_x alpha^(-1))$ to $alpha_x alpha^(-1) = Q^* A Q$ gives $(d / d x) log det(alpha) = "tr"(Q^* A Q)$. Because $Q_0$ spans an invariant subspace of $A_(plus.minus)$ at spatial infinity, the fixed constant $sigma_(plus.minus)(lambda) = "tr"(Q_0^* A_(plus.minus)(lambda) Q_0)$ equals the sum of the asymptotic spatial eigenvalues of that subspace. Subtracting this fixed constant (rather than the varying trace $"tr"(Q(x)^* A_(plus.minus) Q(x))$) removes the exact exponential growth at infinity while keeping $tilde(gamma)(x)$ strictly proportional to $det(alpha(x)) exp(-sigma_(plus.minus) x)$, proving @eq-radial-log-ode.

  *Preservation of the Stiefel manifold.* Differentiating $Q^* Q$ along $Q_x = (I - Q Q^*) A Q$ gives
  $ (d) / (d x) (Q^* Q) = Q_x^* Q + Q^* Q_x = Q^* A^* (I - Q Q^*) Q + Q^* (I - Q Q^*) A Q. $
  Whenever $Q^* Q = I_k$, we have $(I - Q Q^*) Q = Q - Q I_k = 0$ and $Q^* (I - Q Q^*) = 0$, so $(d / d x)(Q^* Q) = 0$ identically.
]

Integrating @eq-drury-flow–@eq-radial-log-ode forward from $-L$ to $0$ (for the $k_-$-frame $Q_-$) and backward from $+L$ to $0$ (for the $k_+$-frame $Q_+$) gives the analytic Evans function
$ D(lambda) = exp(log tilde(gamma)_- (0) + log tilde(gamma)_+ (0)) det [Q_- (0, lambda), Q_+ (0, lambda)], $ <eq-polar-evans>
storing the logarithmic scale separately to prevent overflow or underflow in extended precision. Alongside the undamped and damped Drury flow $Q_x = (I - Q Q^*) A Q + c Q (I - Q^* Q)$ (`variant = :drury`), `evans_continuous_orth` implements the Davey flow $Q_x = (I - Q (Q^* Q)^(-1) Q^*) A Q$ (`:davey`), the Bridges–Reich flow $Q_x = (I - Q Q^*) A Q - A^* Q (I - Q^* Q)$ (`:bridges_reich`), and discrete polar projection (`:polar`, stepping the centered linear system and projecting via Newton polar iteration at each step) from @Humpherys2006a (Section 3.1).

== Analytic Kato eigenprojection tracking and adaptive winding numbers

Evaluating @eq-polar-evans around a closed contour $Gamma subset CC without sigma_"ess"$ requires the asymptotic initial bases $R_-(lambda)$ and $R_+(lambda)$ to vary analytically along $Gamma$; raw eigensolver outputs introduce arbitrary $lambda$-dependent phases that destroy the argument principle. Following @Kato1995 (Section II.4.2, equations (4.9) and (4.18)) and @Humpherys2006a (Section 2.2), `kato_track_subspace` evolves a basis matrix $R(lambda)$ of $"Range"(P(lambda))$ along $Gamma$ by Kato's linear parallel-transport ODE
$ R'(lambda) = [P'(lambda), P(lambda)] R(lambda), quad [P', P] = P' P - P P', $ <eq-kato-ode>
computing each projection $P(lambda)$ through @thm-schur-sylvester so internal collisions within $E^u$ or $E^s$ never produce singularities. Between consecutive nodes $lambda_j$ and $lambda_(j+1)$, `:continuous` applies Kato's exact local intertwiner $T(P, Q) = (I - (Q - P)^2)^(-1/2) Q$ (expanded in the convergent binomial power series whenever $norm((Q - P)^2) lt.eq.slant 1 / 4$) with Richardson extrapolation over one full and two half steps (and recursive subdivision whenever the gap is wide), while `:discrete` projects $R_(j+1) = Q R_j$ directly.

#proposition[Let $P(lambda)$ be an analytic family of projections ($P(lambda)^2 = P(lambda)$) on a simply connected domain in $CC$, and let $R(lambda)$ solve @eq-kato-ode from initial data satisfying $P(lambda_0) R(lambda_0) = R(lambda_0)$. Then $P(lambda) R(lambda) = R(lambda)$ for every $lambda$ along the contour, and if $L(lambda)$ is the dual left basis satisfying $L(lambda) R(lambda) = I_k$ and $P = R L$, then $L(lambda) R'(lambda) = 0$ identically.] <prop-kato-invariance>

#proof[
  Differentiating $P^2 = P$ gives $P' P + P P' = P'$. Multiplying on the left and right by $P$ yields $P P' P + P P' P = P P' P$, hence $P P' P = 0$. Therefore
  $ P [P', P] = P P' P - P^2 P' = -P P', quad [P', P] P = P' P^2 - P P' P = P' P. $
  Now differentiate the defect $Delta(lambda) := (I - P(lambda)) R(lambda)$ along @eq-kato-ode:
  $ Delta' = -P' R + (I - P) [P', P] R = -P' R + (P' P - P P' + P P') R = -P' (I - P) R = -P' Delta. $
  Since $Delta(lambda_0) = 0$, uniqueness of linear ODE solutions forces $Delta(lambda) equiv 0$, hence $P(lambda) R(lambda) = R(lambda)$ everywhere. Finally, left-multiplying $R' = (P' P - P P') R = P' R - P P' R$ by $L$ and using $L P = L$ gives $L R' = L P' R - L P' R = 0$.
]

Given a simple closed contour $Gamma$ constructed with `semicircle_contour`, `rectangle_contour`, or `circle_contour` (whereas `bromwich_contour` constructs an open vertical segment requiring a closing arc before applying the argument principle), `evans_contour` transports both asymptotic bases analytically via `kato_track_subspace`, evaluates $D(lambda)$ at every node, adaptively inserts midpoints wherever consecutive phase jumps exceed `max_phase_jump`, and returns the integer argument-principle winding number $W = (2 pi)^(-1) sum_j arg(D(lambda_(j+1)) / D(lambda_j))$. Because any finite contour discretization can in principle miss high-multiplicity zeros when initial spacing is too coarse, always confirm winding counts by refining both the starting contour mesh and the spatial step size. Isolated roots are then polished to arbitrary precision (`Float64`, `Double64`, `BigFloat`) by secant or complex Muller iteration (`evans_zeros`).

== Exact unstable eigenvalue of the good Boussinesq solitary wave

The good Boussinesq benchmark $u_(t t) = u_(x x) - u_(x x x x) - (u^2)_(x x)$ of @Humpherys2006a (Section 4) admits the solitary wave $overline(u)(x) = (3 / 2)(1 - s^2) "sech"^2 (k x)$ with $k = sqrt(1 - s^2) / 2$ for $|s| < 1$. Its linearized spectral problem
$ u^((4)) + (2 overline(u) - 1 + s^2) u'' + 4 overline(u)' u' + (2 overline(u)'' + lambda^2) u - 2 s lambda u' = 0 $ <eq-good-boussinesq-ode>
possesses an exact closed-form unstable mode for every subcritical speed $|s| < 1 / 2$ that provides an analytical benchmark for complex Evans shooting.

#proposition[For every wave speed $|s| < 1 / 2$, the linearized good Boussinesq operator @eq-good-boussinesq-ode admits the strictly positive real eigenvalue
$ lambda(s) = (sqrt(3)) / 4 (1 - 4 s^2) > 0 $ <eq-good-boussinesq-exact>
with square-integrable eigenfunction $u(x) = y''(x)$, where $y(x) = exp(-sqrt(3) s x / 2) "sech"(k x)$ and $k = sqrt(1 - s^2) / 2$. At $s = 0.4$, @eq-good-boussinesq-exact evaluates to $lambda(0.4) = 9 sqrt(3) / 100 approx 0.1558845727$.] <prop-good-boussinesq-exact>

#proof[
  Rewriting @eq-good-boussinesq-ode in divergence form $(u'' + (2 overline(u) - 1 + s^2) u)'' - 2 s lambda u' + lambda^2 u = 0$ and setting $u = y''$ integrates twice (with vanishing constants at spatial infinity) to the fourth-order equation $y^((4)) + (2 overline(u) - 1 + s^2) y'' - 2 s lambda y' + lambda^2 y = 0$. Define $y(x) = e^(-a x) "sech"(k x)$ with $a = sqrt(3) s / 2$ and $k = sqrt(1 - s^2) / 2$. Because $|s| < 1 / 2$ implies $a^2 = 3 s^2 / 4 < (1 - s^2) / 4 = k^2$, both $a + k > 0$ and $k - a > 0$, so $y(x)$ and all its derivatives decay exponentially as $x -> plus.minus infinity$; furthermore $y(x) tilde.op 2 e^(-(a + k) x)$ as $x -> +infinity$ implies $y''(x) tilde.op 2 (a + k)^2 e^(-(a + k) x) != 0$, confirming that $u = y''$ is a nontrivial eigenfunction in $L^2 (RR)$.

  Set $t = tanh(k x)$ and $p = "sech"(k x)$, using $p' = -k p t$ and $t' = k p^2$. Direct differentiation of $y = e^(-a x) p$ yields
  $ y' / y &= -(a + k t), \
  y'' / y &= a^2 + k^2 + 2 a k t - 2 k^2 p^2, \
  y^((4)) / y &= (a^2 + k^2)^2 + 4 a^2 k^2 + 4 a k (a^2 + k^2) t \
  &quad - 4 k^2 (3 a^2 + 5 k^2 + 6 a k t) p^2 + 24 k^4 p^4. $
  Substitute $2 overline(u) = 3(1 - s^2) p^2 = 12 k^2 p^2$ and $1 - s^2 = 4 k^2$ into the ratio $y^((4)) / y + (12 k^2 p^2 - 4 k^2) (y'' / y) - 2 s lambda (y' / y) + lambda^2$, and collect powers of $p$ and $t$. The $p^4$ coefficient is $24 k^4 - 24 k^4 = 0$, the $p^2 t$ coefficient is $-24 a k^3 + 24 a k^3 = 0$, and the $p^2$ coefficient is $-4 k^2 (3 a^2 + 5 k^2) + 12 k^2 (a^2 + k^2) + 8 k^4 = 0$. Using $a = sqrt(3) s / 2$ and $a^2 - k^2 = -(1 - 4 s^2) / 4 = -lambda / sqrt(3)$, the $t$ coefficient simplifies to $4 a k (a^2 + k^2) - 8 a k^3 + 2 s lambda k = 4 a k (a^2 - k^2) + 2 s lambda k = -2 s lambda k + 2 s lambda k = 0$. Finally, factoring the algebraic part of the constant term as $(a^2 + k^2)^2 + 4 a^2 k^2 - 4 k^2 (a^2 + k^2) = (a^2 - k^2)(a^2 + 3 k^2)$ and noting that $a^2 + 3 k^2 = 3 s^2 / 4 + 3(1 - s^2) / 4 = 3 / 4$, $2 a s lambda = 3 s^2 (1 - 4 s^2) / 4$, and $lambda^2 = 3 (1 - 4 s^2)^2 / 16$, the constant term evaluates to
  $ -3 / 16 (1 - 4 s^2) + 3 / 4 s^2 (1 - 4 s^2) + 3 / 16 (1 - 4 s^2)^2 = 3 / 16 (1 - 4 s^2) (-1 + 4 s^2 + 1 - 4 s^2) = 0. $
  Every polynomial coefficient in $(p, t)$ vanishes identically, proving @eq-good-boussinesq-exact.
]

The classical shooting value $lambda approx 0.15543141$ tabulated by @Ledoux2010 (Table 1) on the truncated interval $[-8, 8]$ differs from @eq-good-boussinesq-exact by $-4.53 times 10^(-4)$ due solely to the finite domain tail; extending the half-length to $L = 16$ reproduces $9 sqrt(3) / 100$ to nine significant digits ($0.1558845725$).

#drawing("boussinesq_burgers_evans", placement: none, caption: [Left: good Boussinesq Evans function along $lambda in [0.01, 0.21]$ for unstable speed $s = 0.4$ (zero at $9 sqrt(3) / 100 approx 0.155885$, @Humpherys2006a, Figure 1) and stable speed $s = 0.6$, comparing compound-matrix and Drury continuous-orthogonalization engines. Right: viscous Burgers shock Richardson-extrapolated absolute errors at $lambda = 0.2$ across `Float64`, `Double64`, and 192-bit `BigFloat` (where the latter two coincide at the discretization error floor).]) <fig-boussinesq_burgers_evans>

#numbers-table("evansBenchmarks")
