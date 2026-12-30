// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Homoclinic Maslov index, ortho-symplectic QR, and monotonicity <symplectic-maslov>

Every hyperbolic Hamiltonian solitary wave carries a closed loop of unstable Lagrangian subspaces from $x = -infinity$ to $x = +infinity$ whenever $lambda in RR without (sigma_"ess" union sigma_p)$. This chapter proves the exact parity link between the homoclinic Maslov index and the real Evans function, presents both the exterior-algebra ($2n lt.eq.slant 6$) and ortho-symplectic discrete QR ($2n gt.eq.slant 6$) algorithms, establishes the monotonicity condition on $partial_lambda C(x, lambda)$ alongside the non-monotone counterexample of @Chardard2009a, verifies the six-dimensional long-wave–short-wave and seventh-order KdV benchmarks of @Chardard2011a, and records eight verified errata in the primary literature.

== Real Evans function and parity identity

Let $J u_x = C(x, lambda) u$ be a canonical Hamiltonian system on $RR^(2n)$ whose asymptotic limit $B_infinity (lambda) = J^(-1) C_infinity (lambda)$ is strictly hyperbolic at real $lambda in.not sigma_"ess"$. Let $sigma_+ (lambda) > 0$ and $sigma_- (lambda) = -sigma_+ (lambda) < 0$ denote the sums of the unstable and stable eigenvalues of $B_infinity (lambda)$, with unique simple eigenvectors $zeta^+ (lambda), zeta^- (lambda) in and.big^n (RR^(2n))$ normalized by $zeta^+ (lambda) and zeta^- (lambda) = "vol"$. Let $hat(U)(x, lambda) = e^(-sigma_+ x) U(x, lambda)$ solve the general $n$-form rescaled compound equation $hat(U)_x = (B^((n)) (x, lambda) - sigma_+ (lambda) I) hat(U)$ with $lim_(x -> -infinity) hat(U)(x, lambda) = zeta^+ (lambda)$ and let $hat(S)(x, lambda) = e^(-sigma_- x) S(x, lambda)$ decay to $zeta^- (lambda)$ as $x -> +infinity$. Because $"tr"(B) = 0$ implies $sigma_+ + sigma_- = 0$, the real Evans function defined in the matching order
$ D(lambda) "vol" = hat(U)(x, lambda) and hat(S)(x, lambda) $ <eq-real-evans>
is strictly independent of $x$ and satisfies $lim_(x -> +infinity) hat(U)(x, lambda) = D(lambda) zeta^+ (lambda)$ (so the free constant system yields $D(lambda) equiv +1$ for every $n gt.eq.slant 1$) whenever $lambda in.not sigma_p$.

#theorem[Let $lambda in RR without (sigma_"ess" union sigma_p)$ and suppose $zeta^+ (lambda) and zeta^- (lambda) = "vol"$. Then the normalized real Evans function @eq-real-evans and the homoclinic Maslov index $I_"hom" (phi, lambda) = (kappa(+infinity) - kappa(-infinity)) / (2 pi)$ satisfy the exact parity identity (@Chardard2009a, Proposition 19)
$ "sign"(D(lambda)) = (-1)^(I_"hom" (phi, lambda)). $ <eq-evans-maslov-parity>] <thm-evans-parity>

#proof[
  Since $G(hat(U)(x, lambda)) = det(U_"top" (x) - i U_"bot" (x))$ never vanishes on any Lagrangian frame (because $(U_"top" - i U_"bot")^T (U_"top" + i U_"bot") = U_"top"^T U_"top" + U_"bot"^T U_"bot"$ is strictly positive definite), the complex ratio $G(hat(U)(x, lambda)) / |G(hat(U)(x, lambda))|$ lies smoothly on the unit circle for all $x in RR$. Define a continuous real lift $kappa(x)$ by
  $ e^(i kappa(x) / 2) = (G(hat(U)(x, lambda))) / (|G(hat(U)(x, lambda))|), $
  so that squaring recovers $e^(i kappa(x)) = G(hat(U)(x, lambda)) / overline(G(hat(U)(x, lambda)))$. Passing to the limit $x -> +infinity$ using $lim_(x -> +infinity) hat(U)(x, lambda) = D(lambda) zeta^+ (lambda)$ and linearity of $G$ gives
  $ lim_(x -> +infinity) G(hat(U)(x, lambda)) = D(lambda) G(zeta^+ (lambda)) = D(lambda) lim_(x -> -infinity) G(hat(U)(x, lambda)). $
  Dividing both sides by their moduli removes $|D(lambda)| > 0$ and leaves only $"sign"(D(lambda))$:
  $ e^(i kappa(+infinity) / 2) = "sign"(D(lambda)) e^(i kappa(-infinity) / 2). $
  Dividing by $e^(i kappa(-infinity) / 2)$ yields
  $ "sign"(D(lambda)) = e^(i (kappa(+infinity) - kappa(-infinity)) / 2) = e^(i pi I_"hom" (phi, lambda)) = (-1)^(I_"hom" (phi, lambda)), $
  which completes the proof.
]

Every call to `maslov_evans_exterior` and `maslov_evans_qr` checks @eq-evans-maslov-parity automatically and stores the boolean outcome in `MaslovResult.parity_ok`. When $lambda in sigma_p$ (notably $lambda = 0$ for an autonomous solitary wave), $D(lambda) = 0$ and $hat(U)(x, lambda)$ vanishes exponentially at $+infinity$, so direct integration cannot close the loop. Following @Chardard2009a (Section 2.4.3), `maslov_index` detects small $|D(lambda)|$ or near-$pi$ endpoint jumps, probes refined frame solutions at $lambda plus.minus epsilon$ (halving $epsilon$ and verifying central decay under mesh refinement), and returns the midpoint $(I_"hom" (phi, lambda + epsilon) + I_"hom" (phi, lambda - epsilon)) / 2$ with `straddled = true` (where `parity_ok` reports that both side evaluations satisfy parity). Under a monotone pencil, the jump $|I_"hom" (lambda + epsilon) - I_"hom" (lambda - epsilon)|$ equals the eigenvalue multiplicity; on indefinite pencils with cancelling crossings of opposite signs, straddling detects only the net signed jump.

== Ortho-symplectic discrete QR integration for $2n gt.eq.slant 6$

To escape the $binom(2n, n)$ growth of exterior algebra in six and higher dimensions, `maslov_evans_qr` implements the discrete economy-QR algorithm of @Chardard2011a (Section 9) together with an optional continuous symplectic Stiefel Lie-group integrator from `WaveTimeSteppers`. Starting from an orthonormal Lagrangian frame $W(-L) in RR^(2n times n)$ spanning $E^u (B_infinity (lambda))$, each spatial step $x_j -> x_j + Delta x$ advances $W_x = B(x, lambda) W$ by the symplectic implicit midpoint rule, classical RK4, or `StiefelRKMK4`, computes a positive-diagonal economy QR factorization $W(x_j + Delta x) = Q R$ (preserving frame orientation so $det(R) > 0$), adds $sum_i log(R_(i i)) - sigma_+ Delta x$ minus the discrete free-propagator log-growth correction (preventing spurious tail dependence on long domains), sets $W <- Q$, unwraps $e^(i kappa) = det(Q_1 - i Q_2)^2$, and multiplies the terminal signed pairing $det[Q(L), S_infinity] / det[Q(-L), S_infinity]$ by the accumulated exponential scale factor.

#proposition[Let $B(x, lambda) = J^(-1) C(x, lambda)$ be Hamiltonian and let $W_j in RR^(2n times n)$ satisfy $W_j^T J W_j = 0$. One step of the implicit midpoint rule
$ (W_(j+1) - W_j) / (Delta x) = B(x_j + (Delta x) / 2, lambda) (W_(j+1) + W_j) / 2 $ <eq-implicit-midpoint-frame>
satisfies $W_(j+1)^T J W_(j+1) = 0$ identically in exact arithmetic, and right-multiplying $W_(j+1)$ by $R^(-1)$ from any economy QR factorization $W_(j+1) = Q R$ preserves $Q^T J Q = 0$.] <prop-midpoint-lagrangian>

#proof[
  Let $B_m = B(x_j + Delta x / 2, lambda)$ and $W_m = (W_(j+1) + W_j) / 2$. Rewrite the difference of quadratic forms as
  $ W_(j+1)^T J W_(j+1) - W_j^T J W_j = (W_(j+1) - W_j)^T J W_m + W_m^T J (W_(j+1) - W_j). $
  Substituting $W_(j+1) - W_j = Delta x B_m W_m$ from @eq-implicit-midpoint-frame gives
  $ W_(j+1)^T J W_(j+1) - W_j^T J W_j = Delta x W_m^T (B_m^T J + J B_m) W_m. $
  Because $J B_m = C_m$ is symmetric and $J^T = -J$, we have $B_m^T J + J B_m = -(J B_m)^T + J B_m = -C_m + C_m = 0$. Therefore $W_(j+1)^T J W_(j+1) = W_j^T J W_j = 0$. Finally, substituting $W_(j+1) = Q R$ with invertible $R$ gives $R^T (Q^T J Q) R = 0$, hence $Q^T J Q = R^(-T) 0 R^(-1) = 0$.
]

#drawing("qr_symplectic_drift", placement: none, caption: [Left: Lagrangian isotropy defect $alpha(Q) = norm(Q^T J Q)_2$ along the central portion $|x| lt.eq.slant 66$ of the $L = 90$ 6D seventh-order KdV solitary wave comparing symplectic implicit midpoint (machine precision) against unsubdivided explicit RK4 at step sizes $h = 0.30$ and $0.15$. Right: exact additivity of Maslov counts at $lambda = 0.15$ on $2n$-coupled reaction–diffusion rings up to $2n = 12$ computed by ortho-symplectic QR.]) <fig-qr_symplectic_drift>

== Monotonicity and Chardard's non-monotone counterexample

When the spectral pencil $C(x, lambda)$ comes from the second variation of an energy functional with positive-definite mass weight, $partial_lambda C(x, lambda)$ is sign-definite across $RR$. Under positive semidefiniteness ($partial_lambda C gt.eq.slant 0$), every eigenvalue crossing rotates the Maslov angle in the same direction, so $I_"hom" (phi, b) - I_"hom" (phi, a)$ equals the exact number of discrete eigenvalues in $(a, b)$ counted with multiplicity (and analogously $I_"hom" (phi, a) - I_"hom" (phi, b)$ when $partial_lambda C lt.eq.slant 0$).

Without sign-definiteness, eigenvalues can contribute crossings of opposite sign. The modified long-wave–short-wave operator corresponding to the symmetric first-order Hamiltonian matrix of @Chardard2009a (Section 4.2, page 97),
$ L mat(u; w) = mat(-2 u_(x x) - 2 hat(w) u - 2 hat(u) w + 2 nu u; w_(x x) - c w + 6 hat(w) w + 2 hat(u) u) = lambda mat(u; w), $ <eq-nonmonotone-lwsw>
with exact solitary wave $hat(u)(x) = sqrt(2 nu (c - 4 nu)) "sech"(sqrt(nu) x)$ and $hat(w)(x) = 2 nu "sech"^2 (sqrt(nu) x)$ ($c > 4 nu > 0$), has doubly unbounded essential spectrum $(-infinity, -c] union [2 nu, +infinity)$ and indefinite weight $partial_lambda C = "diag"(1, -1, 0, 0)$ (as documented in @rem-chardard-errata, @Chardard2009a equation (4.2.9) prints $+2 hat(u) w$ in the first row, which is incompatible with the symmetric matrix directly below it and destroys the translational zero mode). At $c = 1$ and $nu = 0.21$, the Evans function has five zeros in $(-1, 0.42)$ near $-0.9992, -0.7572, 0, 0.2299$, and $0.3681$: the Maslov index decreases $4 -> 3 -> 2 -> 1$ across the first three zeros and reverses upwards $1 -> 2 -> 3$ across the remaining two. Calling `check_monotonicity` inspects the eigenvalues of $partial_lambda C$ at each spatial sample against its local scale tolerance and returns `status = :indefinite` with `exact_count_valid = false`, ensuring `count_eigenvalues_maslov` reports $|I_"hom" (b) - I_"hom" (a)|$ strictly as a lower bound.

#drawing("lwsw_monotone_vs_nonmonotone", placement: none, caption: [Left: monotone 6D long-wave–short-wave system at $c = 1, nu = 0.2$ verifying sampled subsystem additivity $I_"2D" + I_"4D" = I_"6D"$. Right: non-monotone modified LW–SW counterexample at $c = 1, nu = 0.21$ (@Chardard2009a, Section 4.2, with split horizontal scale near $-1$), showing the staircase decreasing $4 -> 3 -> 2 -> 1$ across the first three sign-bracketed zeros and reversing upwards $1 -> 2 -> 3$ across the last two.]) <fig-lwsw_monotone_vs_nonmonotone>

== Benchmarks and verified literature corrections

The summary table below records quantitative benchmarks across phase-space dimensions two through twelve: the Duffy–Parkes seventh-order KdV mixed solitary wave (the steady seventh-order KdV profile equation $sigma phi^((6)) - phi^((4)) + phi'' - c phi + phi^2 / 2 = 0$ of @Duffy1996 and @Chardard2011a, which admits two exact branches $phi_1$ and $phi_2$ below, with $phi_1$ tabulated here), the twelve-dimensional coupled reaction–diffusion ring, the non-monotone LW–SW scan, and the periodic cnoidal wave and tilted-well front analyzed in @periodic-fronts:
$ phi_1 (x) = (1039500) / (2159^2) ("sech"^6 (k_1 x) + "sech"^4 (k_1 x)), quad k_1 = sqrt(25 / 2159), quad sigma_1 = 2159 / 10000, quad c_1 = 710000 / 2159^2, $
$ phi_2 (x) = (519750) / (769^2) "sech"^6 (k_2 x), quad k_2 = sqrt(25 / 1538), quad sigma_2 = 769 / 2500, quad c_2 = 180000 / 769^2. $

#numbers-table("symplecticBenchmarks")

#remark[Direct verification against the primary sources and independent thirty-digit arithmetic uncovered eight typographical or sign-convention discrepancies in the published literature that are documented and corrected in `MaslovEvans`:
1. In @Chardard2011a (Section 4.2 versus equations (4.4)–(4.5)), the general expansion of the Hodge-dual Plücker–Maslov linear form requires the factor $(-i)^(n - r)$ for each lexical multi-index with $r$ entries in $\{1, dots, n\}$, matching equations (4.4)–(4.5) rather than the opposite sign printed in the general formula of Section 4.2.
2. In @Chardard2011a (Section 7, preprint page 14, equation (7.4)), the third row of the $6 times 6$ reaction–diffusion matrix $A(x, lambda)$ prints `(0, 0, 0, 1, 0, 1)` where column 4 must be `0`, giving `(0, 0, 0, 0, 0, 1)` so that $W_(3, x) = w_x = W_6$ and $J A$ is symmetric. On the same page, the eigenvalue radical prints $(c_2 - c_3)^3$ instead of $(c_2 - c_3)^2$ (repeated in @Chardard2015, printed page 25), and the root list prints $sigma_1 = gamma$ instead of $sigma_2 = gamma$.
3. In @Chardard2011a (Section 8.2, preprint page 18), row 5 of the $6 times 6$ seventh-order KdV generator $A(x, lambda)$ must read `(0, 0, -1, 0, 0, 0)` (since $W_5 = -u_x$ implies $W_(5, x) = -u_(x x) = -W_3$) and row 6 must read `(0, -1, 1, 0, 0, 0)` (since $W_6 = sigma u_(x x x)$ implies $W_(6, x) = sigma u_(4 x) = W_3 - W_2$), restoring exact symmetry of $C = J A$.
4. In @Chardard2011a, equation (2.6) defines $e^(i kappa) = det(U - i V) / det(U + i V)$ with $J = mat(0, -I; I, 0)$, which produces a positive staircase ($0, +1, +2, +3, +4$) for $partial_lambda C gt.eq.slant 0$, whereas Figures 1, 2, 4, and 5 plot the opposite orientation ($0, -1, -2, -3, -4$) corresponding to $J = mat(0, I; -I, 0)$ (as coded in @Chardard2009a, Appendix I). `MaslovEvans` enforces the consistent positive-staircase convention of @eq-maslov-angle throughout.
5. In @Chardard2015 (Section 12, page 24), the Hamiltonian $H(u)$ of the three-coupled reaction–diffusion system prints $2(u_1^3 + u_2^3 + u_3^2)$ where the last cubic term is $u_3^3$.
6. In @Chardard2011 (Section 6, printed page 185, Table 1), the fourth critical obstacle half-spacing at $F = 1.2$ and $beta = -0.3$ is printed as $6.46378$, whereas independent thirty-digit shooting and `forced_kdv_critical_lengths` both locate $L_4 (-0.3) = 6.464043219$, a discrepancy of $2.63 times 10^(-4)$ (while the remaining nine printed entries agree within $5 times 10^(-5)$, reflecting five-digit rounding and finite shooting precision). On the same printed page, the prose below that table inadvertently swaps the unstable and stable cases when writing `If N_unst = 0, the stationary solution is unstable`.
7. In @Chardard2009a (Section 4.2, page 97, equation (4.2.9)), the first component of the modified long-wave–short-wave operator prints $+2 hat(u) w$ instead of $-2 hat(u) w$; the symmetric Hamiltonian matrix directly below equation (4.2.9) requires $-2 hat(u) w$ in the first row and $+2 hat(u) u$ in the second, which preserves both symmetry of $C$ and the translational zero mode at $lambda = 0$.
8. In @Chardard2011 (Section 6, printed page 184), the prose states the essential spectrum of the forced-KdV Hessian as $[2(F - 1), +infinity)$, whereas the governing linearized system in equation (2.5) on printed page 177 has far-field dispersion $lambda = -(F - 1) - kappa^2 / 6$, placing the essential spectrum on $(-infinity, -(F - 1)]$.] <rem-chardard-errata>
