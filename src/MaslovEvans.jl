# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    MaslovEvans

Compute spatial-ODE Evans functions, symplectic Maslov indices, conjugate
points, periodic power-method indices, continuous-orthogonalization polar
Evans functions with analytic Kato eigenprojection tracking, Lazutkin–Treschev
homoclinic transversality invariants, Kapitula Hamiltonian–Krein instability
indices, edge bifurcations, and Sturm–Liouville spectra in generic
floating-point precision (`Float32`, `Float64`, `Double64`, and `BigFloat`).

For canonical Hamiltonian systems `J u_x = C(x, λ) u` on `ℝ^{2n}` with
`J = [0 −I; I 0]` and symmetric `C(x, λ)`, Pillar 1 implements the
exterior-algebra (`2n ⩽ 6`) and ortho-symplectic discrete QR (`2n ⩾ 6`)
Maslov–Evans framework of [Chardard et al. (2009)](@cite:Chardard2009b),
[Chardard (2009)](@cite:Chardard2009a), and
[Chardard et al. (2011)](@cite:Chardard2011a), the periodic exterior-algebra
power method of [Chardard et al. (2006)](@cite:Chardard2006) and
[Chardard (2007)](@cite:Chardard2007), Souriau subangles and conjugate points
for fronts and dark solitary waves, the symplectified Gram Evans function and
Lazutkin–Treschev homoclinic transversality theorem of
[Chardard and Bridges (2015)](@cite:Chardard2015), multi-pulse Maslov
classification and Gorshkov–Ostrovsky reductions following
[Chardard et al. (2009)](@cite:Chardard2009), and forced-KdV table-top
stability following [Chardard et al. (2011)](@cite:Chardard2011).

For general non-Hamiltonian, viscous, damped, and dissipative systems
`u_x = A(x, λ) u` on `ℂ^m`, Pillar 2 implements the continuous-orthogonalization
polar-coordinate Evans engine of [Humpherys and Zumbrun (2006)](@cite:Humpherys2006a)
and [Ledoux et al. (2010)](@cite:Ledoux2010) paired with analytic Kato
eigenprojection tracking following [Kato (1995)](@cite:Kato1995), together with
the Hamiltonian–Krein instability index of
[Kapitula and Promislow (2013)](@cite:Kapitula2013) and edge-bifurcation
uniformizing continuation following [Kapitula and Sandstede (2002)](@cite:Kapitula2002).

```jldoctest
julia> using MaslovEvans

julia> sys = poschl_teller_system(2);

julia> res = maslov_index(sys, 0.5; L = 12.0, steps = 400);

julia> res.maslov_index == 2 && res.parity_ok
true
```
"""
module MaslovEvans

using LinearAlgebra: Diagonal, I, UpperTriangular, det, dot, eigen, eigvals,
                     issuccess, lu, mul!, norm, opnorm, qr, schur, tr, transpose
using Random: AbstractRNG, MersenneTwister
import WaterWaveBase
import WaveTimeSteppers

# Core problem, option, error, and result types
export MaslovEvansError
export AbstractSpatialSystem, HamiltonianSpatialSystem, GeneralSpatialSystem, SturmLiouvilleProblem
export ExteriorAlgebraPlan, MonotonicityVerdict
export MaslovResult, PeriodicMaslovResult, SubangleCrossing, FrontMaslovResult
export EvansEvaluation, KatoBasisPath, WindingResult, EvansRootResult
export TransversalityResult, HomoclinicBifurcationEvent
export KreinIndexVerdict, EdgeBifurcationResult
export MultiPulseDiagnosis, ForcedKdVResult, SturmLiouvilleResult

# Generic linear algebra, symplectic forms, asymptotic splitting, and ODE helpers
export canonical_J, symplectic_form, symplectic_pairing_matrix
export generic_schur, generic_eigen, generic_qr, generic_det, generic_opnorm
export lagrangian_defect, orthogonality_defect
export split_asymptotic_subspaces, symplectic_asymptotic_basis

# Sparse exterior algebra, compound matrices, and Plücker–Maslov forms
export wedge_basis, wedge_product, frame_to_wedge, wedge_pairing
export SparseCompoundPlan, compound_plan, compound_matrix, compound_action!
export induced_reversor, symplectic_two_form, plucker_defect
export plucker_maslov_form, maslov_angle_unit
export souriau_matrix, souriau_subangles, souriau_polynomial_coeffs

# Pillar 1A: Symplectic exterior-algebra and ortho-symplectic QR Maslov–Evans
export check_monotonicity, maslov_evans_exterior, maslov_evans_qr
export maslov_index, maslov_sweep, count_eigenvalues_maslov

# Pillar 1B: Periodic exterior-algebra power method and Souriau fronts / conjugate points
export periodic_maslov_index, periodic_to_solitary_limit
export conjugate_points, front_maslov_index

# Pillar 1C & 2A: Complex, symplectified, and continuous-orthogonalization Evans + Kato + roots
export evans_compound, evans_symplectic, kato_track_subspace, evans_continuous_orth
export evans_function, semicircle_contour, rectangle_contour, circle_contour, bromwich_contour
export evans_contour, evans_zeros

# Pillar 1D & 2B: Transversality, Krein index, edge bifurcations, multi-pulse, forced-KdV, SL
export lazutkin_treschev, verify_maslov_parity, detect_homoclinic_bifurcation
export hamiltonian_krein_index, edge_bifurcation_analysis
export multipulse_maslov_formula, gorshkov_ostrovsky_interaction
export forced_kdv_tabletop_system, forced_kdv_rotation_count, forced_kdv_critical_lengths
export sturm_liouville_evans, sturm_liouville_eigenvalues

# Canonical verified benchmark systems and exact analytical formulas
export poschl_teller_system, poschl_teller_evans_exact, poschl_teller_eigenvalues
export coupled_rd_system, coupled_rd_eigenvalues, coupled_rd_transversality_exact
export kawahara_solitary_profile, kawahara_multipulse_profile
export kawahara_hamiltonian_system, kawahara_spectral_system
export lwsw_system, kdv7_system, kdv7_discriminant_locus
export good_boussinesq_system, viscous_burgers_shock_system, burgers_shock_evans_exact
export nls_soliton_system, perturbed_nls_edge_system, kdv_cnoidal_system

include("types.jl")
include("linear_algebra.jl")
include("exterior_algebra.jl")
include("symplectic_maslov.jl")
include("periodic_fronts.jl")
include("evans_engines.jl")
include("transversality_krein_edge.jl")
include("benchmarks.jl")

end
