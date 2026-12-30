<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Exterior algebra, sparse compounds, and symplectic linear algebra

A decaying plane can vary smoothly even when two of its spatial eigenvalues coincide.

The algorithms of [Chardard2009a](@cite), Chapter 2, and [Chardard2011a](@cite), Sections 3 and 4, represent the plane by its oriented volume. See [exterior-algebra](@manual) for the sign conventions and derivations.

## Choose the far-field spaces

Write a canonical system as ``J u_x = C(x,\lambda) u`` with symmetric ``C`` and `J = [0 −I; I 0]`. The spatial generator is ``B=J^{-1}C``, so ``B`` and ``C`` have the same units in scaled state coordinates. The pairing ``\Omega(u,v)=u^T J v`` is bilinear, including for complex vectors.

For a hyperbolic limiting matrix [`split_asymptotic_subspaces`](@ref) separates growing and decaying modes by an ordered complex Schur factorization and a triangular Sylvester solve. Coalescence within either group leaves its spectral projection regular while the groups remain separated. A spatial exponent on the imaginary axis breaks the splitting. For a real Hamiltonian limit, [`symplectic_asymptotic_basis`](@ref) maps `[I; 0]` to the stable plane and `[0; I]` to the unstable plane.

The linear algebra routines use LAPACK where available for `Float32` and `Float64`. Generic algorithms support `Double64` and `BigFloat`. Construct the system, profile and spectral samples in the intended precision so that the input data retain their significant digits.

## Count sparse entries and follow the angle

Each column of the additive compound contains a diagonal sum and at most ``k(m-k)`` single-index replacements. The bound ``(1+k(m-k))\mathrm{C}(m,k)`` counts structural entries. The arithmetic cost also includes forming the diagonal sums and accumulating the products. Build [`compound_plan`](@ref) once for fixed ``m`` and ``k``, then reuse it with [`compound_action!`](@ref).

For the frame `W = [U; V]` with exterior coordinates ``Z``, [`plucker_maslov_form`](@ref) represents ``G(Z)=\mathrm{det}(U-iV)``. The function [`maslov_angle_unit`](@ref) returns ``e^{i\kappa}=G(Z)/G(Z)^{*}``, where the star denotes conjugation. In four dimensions the exact rescaled flow attracts nearby states to ``\Lambda(2)``. Explicit Runge–Kutta stepping requires a stable step size. Compare [`plucker_defect`](@ref) on successive meshes.

## Spatial systems and diagnostics

```@docs
AbstractSpatialSystem
HamiltonianSpatialSystem
GeneralSpatialSystem
MaslovEvansError
ExteriorAlgebraPlan
SparseCompoundPlan
```

## Symplectic and generic linear algebra

```@docs
canonical_J
symplectic_form
symplectic_pairing_matrix
generic_schur
generic_eigen
generic_qr
generic_det
generic_opnorm
lagrangian_defect
orthogonality_defect
split_asymptotic_subspaces
symplectic_asymptotic_basis
```

## Exterior products, compounds, and Souriau forms

```@docs
wedge_basis
wedge_product
frame_to_wedge
wedge_pairing
compound_plan
compound_matrix
compound_action!
induced_reversor
symplectic_two_form
plucker_defect
plucker_maslov_form
maslov_angle_unit
souriau_matrix
souriau_subangles
souriau_polynomial_coeffs
```
