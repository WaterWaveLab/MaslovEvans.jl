// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Exterior algebra, sparse compounds, and symplectic splitting <exterior-algebra>

Integrating a linear spatial ordinary differential equation directly on $RR^(2n)$ or $CC^m$ fails rapidly whenever the asymptotic spectrum contains more than one unstable spatial eigenvalue, because the fastest growing mode overwhelms every slower unstable direction and collapses the computed frame to rank one. Lifting the flow onto an exterior power turns the entire $k$-dimensional unstable subspace into a single simple dominant eigenvector, while ordered complex Schur–Sylvester splitting isolates the asymptotic unstable and stable spectral projections without breaking down when internal spatial eigenvalues coalesce. This chapter establishes both algebraic foundations in full, proves the exponential attractivity of the four-dimensional Lagrangian Grassmannian, and fixes the sparse compound-matrix and Plücker–Maslov formulas shared by every solver in `MaslovEvans`.

== Ordered complex Schur–Sylvester asymptotic splitting

Consider a general spatial matrix $A_infinity in CC^(m times m)$ that is strictly hyperbolic, meaning that every eigenvalue $mu_j$ of $A_infinity$ satisfies $|"Re"(mu_j)| > 0$. Let $k_-$ denote the number of eigenvalues with strictly positive real part and $k_+ = m - k_-$ the number with strictly negative real part. Constructing the oblique spectral projection $P_u$ onto the unstable subspace $E^u (A_infinity)$ from individual eigenvectors $R(L^* R)^(-1) L^*$ fails whenever two eigenvalues inside $E^u$ or $E^s$ collide into a Jordan block, an event that occurs routinely along closed contours in the complex spectral plane.

#theorem[Let $A_infinity in CC^(m times m)$ be hyperbolic with $k_-$ eigenvalues in the open right half-plane and $k_+ = m - k_-$ eigenvalues in the open left half-plane. Let $A_infinity = Q S Q^*$ be an ordered complex Schur factorization with unitary $Q = [Q_1, Q_2]$ and block upper-triangular $S = mat(S_(11), S_(12); 0, S_(22))$, where every diagonal entry of $S_(11) in CC^(k_- times k_-)$ has positive real part and every diagonal entry of $S_(22) in CC^(k_+ times k_+)$ has negative real part. Then the upper-triangular Sylvester equation
$ S_(11) X - X S_(22) = S_(12) $ <eq-sylvester-proj>
admits a unique solution $X in CC^(k_- times k_+)$, and the matrices $L_u = [I_(k_-), X] Q^*$ and $P_u = Q_1 L_u$ satisfy $L_u Q_1 = I_(k_-)$, $P_u^2 = P_u$, $A_infinity P_u = P_u A_infinity$, $"Range"(P_u) = E^u (A_infinity)$, and $ker(P_u) = E^s (A_infinity)$.] <thm-schur-sylvester>

#proof[
  *Existence and uniqueness of the Sylvester factor.* Because $S_(11)$ and $S_(22)$ are upper triangular, the $(i, j)$ entry of @eq-sylvester-proj reads
  $ (S_(11, i i) - S_(22, j j)) X_(i j) = S_(12, i j) - sum_(l=i+1)^(k_-) S_(11, i l) X_(l j) + sum_(r=1)^(j-1) X_(i r) S_(22, r j). $
  For every pair $(i, j)$, the strict separation $"Re"(S_(11, i i)) > 0 > "Re"(S_(22, j j))$ guarantees $"Re"(S_(11, i i) - S_(22, j j)) > 0$, so the scalar divisor $S_(11, i i) - S_(22, j j)$ never vanishes. Sweeping $j = 1, dots, k_+$ from left to right and $i = k_-, dots, 1$ from bottom to top determines every entry $X_(i j)$ uniquely in exact arithmetic regardless of whether $S_(11)$ or $S_(22)$ contains repeated or defective eigenvalues.

  *Idempotency and biorthogonality.* Since $Q$ is unitary, $Q^* Q_1 = mat(I_(k_-); 0)$. Multiplying on the left by $[I_(k_-), X]$ yields $L_u Q_1 = [I_(k_-), X] mat(I_(k_-); 0) = I_(k_-)$. Consequently $P_u^2 = Q_1 (L_u Q_1) L_u = Q_1 L_u = P_u$, so $P_u$ is a projection of rank $k_-$ onto $"Range"(Q_1)$.

  *Commutation and invariant subspaces.* In the unitary basis $Q$, the matrix $P_u$ has block form $tilde(P) = Q^* P_u Q = mat(I_(k_-), X; 0, 0)$. Direct block multiplication gives
  $ S tilde(P) = mat(S_(11), S_(11) X; 0, 0), quad tilde(P) S = mat(S_(11), S_(12) + X S_(22); 0, 0). $
  By @eq-sylvester-proj, $S_(11) X = S_(12) + X S_(22)$, hence $S tilde(P) = tilde(P) S$ and therefore $A_infinity P_u = Q S tilde(P) Q^* = Q tilde(P) S Q^* = P_u A_infinity$. Since $A_infinity Q_1 = Q_1 S_(11)$ and every eigenvalue of $S_(11)$ lies in the open right half-plane, $"Range"(Q_1) = E^u (A_infinity)$. Finally, because $P_u$ commutes with $A_infinity$ and has complementary nullity $k_+$, its kernel is $A_infinity$-invariant and carries the spectrum of $S_(22)$, proving $ker(P_u) = E^s (A_infinity)$.
]

For a real hyperbolic Hamiltonian matrix $B_infinity = J^(-1) C_infinity in RR^(2n times 2n)$, the spectrum is symmetric across the imaginary axis, so $k_- = k_+ = n$, and both $E^s (B_infinity)$ and $E^u (B_infinity)$ are real $n$-dimensional Lagrangian subspaces satisfying $S^T J S = 0$ and $U^T J U = 0$. Given real orthonormal bases $S, U in RR^(2n times n)$ of $E^s$ and $E^u$, the $n times n$ symplectic pairing $N = S^T J U$ is nonsingular because $RR^(2n) = E^s plus.o E^u$ and $J$ is nondegenerate. Setting $tilde(U) = -U N^(-1)$ produces the canonical symplectic matrix $R = [S, tilde(U)]$ satisfying
$ R^T J R = mat(S^T J S, S^T J tilde(U); tilde(U)^T J S, tilde(U)^T J tilde(U)) = mat(0, -I_n; I_n, 0) = J, $ <eq-canonical-symplectic-R>
whose exact inverse is $R^(-1) = -J R^T J$. This canonical change of coordinates sends the reference planes $mat(I_n; 0)$ and $mat(0; I_n)$ directly onto $E^s (B_infinity)$ and $E^u (B_infinity)$ (`symplectic_asymptotic_basis`).

== Multi-alternate compound matrices and sparse action

Let $e_1, dots, e_m$ denote the standard basis of $CC^m$. For $1 lt.eq.slant k lt.eq.slant m$, the $k$-th exterior power $and.big^k (CC^m)$ has dimension $binom(m, k)$ with lexical basis
$ e_(i_1) and dots.c and e_(i_k), quad 1 lt.eq.slant i_1 < i_2 < dots.c < i_k lt.eq.slant m. $
Whenever $u_1 (x), dots, u_k (x)$ solve $u_x = A(x, lambda) u$, the exterior product $U(x) = u_1 (x) and dots.c and u_k (x)$ satisfies the induced linear differential equation
$ U_x = A^((k)) (x, lambda) U, $ <eq-compound-ode>
where the additive $k$-th compound matrix $A^((k))$ is defined by the Leibniz derivation rule (@Allen2002; @Chardard2009a, Proposition 14; @Chardard2011a, equation (3.10)):
$ A^((k)) (u_1 and dots.c and u_k) = sum_(a=1)^k u_1 and dots.c and (A u_a) and dots.c and u_k. $ <eq-compound-leibniz>

#proposition[Let $I = (i_1 < dots.c < i_k)$ and $J = (j_1 < dots.c < j_k)$ be lexical basis multi-indices of $and.big^k (CC^m)$. Every entry of $A^((k))$ vanishes unless $I$ and $J$ either coincide or differ by a single element:
1. Diagonal entry ($I = J$): $(A^((k)))_(I, I) = sum_(a=1)^k A_(i_a, i_a)$.
2. Off-diagonal entry: if replacing $j_a in J$ by $r in.not J$ and sorting into ascending order places $r$ at slot $b$ to yield $I$, then $(A^((k)))_(I, J) = (-1)^(a + b) A_(r, j_a)$.

The total number of potentially nonzero entries of $A^((k))$ is $(k(m - k) + 1) binom(m, k)$.] <prop-sparse-compound>

#proof[
  Expanding $A e_(j_a) = sum_(r=1)^m A_(r, j_a) e_r$ inside @eq-compound-leibniz gives
  $ A^((k)) (e_(j_1) and dots.c and e_(j_k)) = sum_(a=1)^k sum_(r=1)^m A_(r, j_a) (e_(j_1) and dots.c and e_(j_(a-1)) and e_r and e_(j_(a+1)) and dots.c and e_(j_k)). $
  For $r = j_a$, the wedge product reproduces $e_(j_1) and dots.c and e_(j_k)$ with coefficient $A_(j_a, j_a)$; summing over $a = 1, dots, k$ yields the diagonal sum. For $r in J$ with $r != j_a$, the basis vector $e_r$ appears twice in the wedge product, which vanishes identically by alternating antisymmetry. For $r in.not J$, moving $e_r$ from position $a$ to its sorted position $b$ requires $|a - b|$ adjacent transpositions, contributing the sign $(-1)^(|a - b|) = (-1)^(a + b)$ and producing the basis tuple $I$. Since each of the $binom(m, k)$ columns has one diagonal entry and $k(m - k)$ choices of $(a, r)$ with $r in.not J$, the exact count of structural transitions is $(k(m - k) + 1) binom(m, k)$.
]

For a real or complex $m times m$ matrix $R$ (such as a spatial reversor), the multiplicative induced map $R^([k]) (u_1 and dots.c and u_k) = (R u_1) and dots.c and (R u_k)$ has matrix entries equal to the $k times k$ minors $det(R_(I, J))$ in lexical order (`induced_reversor`), satisfying $(R_1 R_2)^([k]) = R_1^([k]) R_2^([k])$ by the Cauchy–Binet formula. Precomputing the integer transition arrays of @prop-sparse-compound once in `compound_plan` allows `compound_action!` to evaluate $A^((k)) U$ without allocating or assembling dense matrices.

== Plücker–Maslov linear form and exponential attractivity of $Lambda(2)$

On canonical phase space $RR^(2n)$ with $J = mat(0, -I_n; I_n, 0)$, a frame $W = mat(U; V) in RR^(2n times n)$ spans a Lagrangian plane $W in Lambda(n)$ if and only if $W^T J W = V^T U - U^T V = 0$. Defining the complex vectors $c_j = e_j - i J e_j = e_j - i e_(n+j)$ for $j = 1, dots, n$ produces the exact identity (@Chardard2011a, equation (4.1)):
$ det(U - i V) = det([c_1, dots, c_n]^T W) = [[c_1 and dots.c and c_n, Z]]_n =: G(Z), $ <eq-plucker-maslov-G>
where $Z = w_1 and dots.c and w_n in and.big^n (RR^(2n))$ is the Plücker $n$-form of $W$ and $[[dot, dot]]_n$ is the bilinear (unconjugated) induced pairing on $and.big^n (CC^(2n))$. Expanding $c_1 and dots.c and c_n = product_(j=1)^n (e_j - i e_(n+j))$ gives the exact closed-form coefficient of each lexical basis element $e_(i_1) and dots.c and e_(i_n)$: it is nonzero if and only if the reduced residues modulo $n$ form a permutation $pi$ of $\{1, dots, n\}$, in which case its coefficient is $(-i)^(n - r) "sgn"(pi)$ where $r$ counts indices in $\{1, dots, n\}$. In four dimensions ($n = 2$, lexical basis $(12), (13), (14), (23), (24), (34)$),
$ G(Z) = Z_1 - i Z_3 + i Z_4 - Z_6, $ <eq-plucker-G-4d>
and in six dimensions ($n = 3$, 20 lexical triples),
$ G(Z) = Z_(123) - Z_(156) + Z_(246) - Z_(345) - i Z_(126) + i Z_(135) - i Z_(234) + i Z_(456), $ <eq-plucker-G-6d>
matching @Chardard2011a, equation (4.4). Because $G(Z)$ is linear in $Z$, any nonzero real rescaling of $Z$ cancels in the Maslov angle ratio $e^(i kappa) = G(Z) / G(Z)^*$.

A remarkable geometric property discovered in @Chardard2009b and @Chardard2009a (Section 2.4.2) explains why ordinary non-symplectic Runge–Kutta integration of the rescaled 2-form ODE
$ hat(U)_x = (B^((2)) (x, lambda) - sigma_+ (lambda) I) hat(U) $ <eq-rescaled-4d>
preserves the four-dimensional Lagrangian Grassmannian $Lambda(2) subset PP(and.big^2 (RR^4))$ to machine accuracy without projection.

#theorem[Let $B(x, lambda) = J^(-1) C(x, lambda) in RR^(4 times 4)$ be Hamiltonian (so $B^T J + J B = 0$ and $"tr"(B) = 0$), let $sigma_+ > 0$ be the sum of the unstable asymptotic eigenvalues, and let $omega = e_1 and e_3 + e_2 and e_4 in and.big^2 (RR^4)$ denote the canonical symplectic two-form. Along every solution $hat(U)(x)$ of @eq-rescaled-4d, the Grassmann–Plücker invariant $I_1 (hat(U)) = hat(U) and hat(U)$ and the Lagrangian isotropy invariant $I_2 (hat(U)) = omega and hat(U)$ decay exponentially:
$ I_1 (hat(U)(x)) = e^(-2 sigma_+ (x - x_0)) I_1 (hat(U)(x_0)), quad I_2 (hat(U)(x)) = e^(-sigma_+ (x - x_0)) I_2 (hat(U)(x_0)). $ <eq-lambda2-decay>
Consequently, $Lambda(2)$ is an exponentially attracting invariant manifold of @eq-rescaled-4d.] <thm-lambda2-attractivity>

#proof[
  *Symplectic invariance of $omega$.* First verify that $B^((2)) omega = 0$. Write $B = mat(B_(11), B_(12); B_(21), B_(22))$ with $2 times 2$ blocks; the Hamiltonian condition $J B = C = C^T$ enforces $B_(12)^T = B_(12)$, $B_(21)^T = B_(21)$, and $B_(22) = -B_(11)^T$. Applying @eq-compound-leibniz to $omega = sum_(j=1)^2 e_j and e_(j+2)$ yields
  $ B^((2)) omega &= sum_(j=1)^2 (B e_j and e_(j+2) + e_j and B e_(j+2)) \
  &= sum_(j, l=1)^2 (B_(l, j) e_l and e_(j+2) + B_(l+2, j) e_(l+2) and e_(j+2) + B_(l, j+2) e_j and e_l + B_(l+2, j+2) e_j and e_(l+2)). $
  The $e_l and e_(j+2)$ coefficient is $B_(l, j) + B_(j+2, l+2) = B_(l, j) - B_(l, j) = 0$ by $B_(22) = -B_(11)^T$. The $e_(l+2) and e_(j+2)$ sum vanishes because $B_(l+2, j) = B_(j+2, l)$ is symmetric while $e_(l+2) and e_(j+2)$ is antisymmetric, and the $e_j and e_l$ sum vanishes identically because $B_(l, j+2) = B_(j, l+2)$ is symmetric while $e_j and e_l$ is antisymmetric. Thus $B^((2)) omega = 0$.

  *Trace identity for $I_1$.* For any 2-forms $X, Y in and.big^2 (RR^4)$, the derivation property of $B^((2))$ yields $B^((2)) (X) and Y + X and B^((2)) (Y) = "tr"(B) (X and Y)$. Since $B$ is Hamiltonian, $"tr"(B) = "tr"(B_(11)) - "tr"(B_(11)^T) = 0$. Differentiating $I_1 (hat(U)) = hat(U) and hat(U)$ along @eq-rescaled-4d gives
  $ d / (d x) (hat(U) and hat(U)) &= (B^((2)) hat(U) - sigma_+ hat(U)) and hat(U) + hat(U) and (B^((2)) hat(U) - sigma_+ hat(U)) \
  &= "tr"(B) (hat(U) and hat(U)) - 2 sigma_+ (hat(U) and hat(U)) = -2 sigma_+ I_1 (hat(U)). $
  Integrating this scalar linear equation from $x_0$ to $x$ yields the first identity of @eq-lambda2-decay.

  *Decay of $I_2$.* Differentiating $I_2 (hat(U)) = omega and hat(U)$ and using $"tr"(B) = 0$ together with $B^((2)) omega = 0$ gives
  $ d / (d x) (omega and hat(U)) = omega and (B^((2)) hat(U) - sigma_+ hat(U)) = (omega and B^((2)) hat(U) + B^((2)) omega and hat(U)) - sigma_+ (omega and hat(U)) = -sigma_+ I_2 (hat(U)). $
  Integrating from $x_0$ to $x$ yields the second identity of @eq-lambda2-decay. Along the exact flow with $sigma_+ > 0$, any perturbation off $Lambda(2)$ decays exponentially; for explicit Runge–Kutta integrators, step sizes within the stability region keep discretization perturbations damped along the trajectory.
]

#drawing("lambda2_attractivity", placement: none, caption: [Left: exponential decay of normalized perturbations to the Grassmann–Plücker invariant $I_1$ (slope $-2$ in $sigma_+ x$) and Lagrangian invariant $I_2$ (slope $-1$ in $sigma_+ x$) along the rescaled 4D flow @eq-rescaled-4d, verifying @thm-lambda2-attractivity. Right: state-space growth of exterior algebra $binom(2n, n)$ versus ortho-symplectic frames $2n^2$ showing the crossover at $2n = 6$.]) <fig-lambda2_attractivity>

As the right panel of @fig-lambda2_attractivity illustrates, exterior algebra is cheaper than frame integration in four dimensions ($6$ versus $8$ unknowns), comparable in six dimensions ($20$ versus $18$ unknowns), and rapidly overtaken by ortho-symplectic QR for $2n gt.eq.slant 8$ ($70$ versus $32$ at $2n = 8$, and $924$ versus $72$ at $2n = 12$). This exact complexity crossover governs the automatic dispatch built into `maslov_index`.
