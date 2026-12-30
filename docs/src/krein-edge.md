<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Kapitula Hamiltonian–Krein index and edge bifurcations

The Hamiltonian–Krein index can force a real growing mode without locating its eigenvalue.

The index theorem of [Kapitula2004b](@cite) and [Kapitula2013](@cite), Theorem 7.1.5, uses the negative directions of the action Hessian and the constraints imposed by symmetries. See [krein-edge-topography](@manual) and the [Krein, edge and topography tutorial](tutorial-krein-edge-topography.md).

## Count with multiplicity

For a finite Morse index and a nonsingular symmetric constraint matrix ``D``, the identity under the theorem's kernel and spectral hypotheses is ``K_{\mathrm{Ham}}=n(L)-n(D)=k_r+2k_c+2k_i^{-}``. Count positive real eigenvalues in ``k_r`` and open first-quadrant eigenvalues in ``k_c`` with algebraic multiplicity. The term ``k_i^{-}`` counts negative directions of the energy form on generalized eigenspaces along the positive imaginary axis only.

Supply the negative count of the Hessian to [`hamiltonian_krein_index`](@ref). When deriving it from [`maslov_index`](@ref), first check the orientation and monotonicity of the pencil and account for translation. The call `hamiltonian_krein_index(2, -1.0)` gives an odd index of one. The two doubled contributions are even, so at least one positive real eigenvalue must exist. An even index alone does not identify the individual contributions. Inspect `.classification` before using the bounds, since a singular constraint invalidates this inference.

## Choose the sheet at a spectral edge

Near a simple branch point write ``\lambda=\lambda_{\mathrm{branch}}\pm\gamma^2`` with the sign determined by dispersion. The continued Evans function in [Kapitula2002](@cite) and [Kapitula2013](@cite), Sections 9.5 and 10.4, distinguishes the two signs of the decay exponent. With decaying modes oriented towards the physical sheet, ``\mathrm{Re}\,\gamma>0`` gives an eigenvalue and ``\mathrm{Re}\,\gamma<0`` gives a resonance.

For [`perturbed_nls_edge_system`](@ref) at unit frequency choose `branch_sign = -1` in [`edge_bifurcation_analysis`](@ref). The Schrödinger edge has ``\lambda=1-\gamma^2`` with ``\gamma(\epsilon)=(\sqrt{9+4\epsilon}-3)/2 \approx \epsilon/3``. Check `.predicted_slope` against one third and read `.gamma_roots` with `.is_genuine_eigenvalue`. A simple zero requires ``\partial_{\gamma}\hat{E}(0,0)\neq 0``. A slope with vanishing real part requires higher-order analysis to decide the sheet.

## Krein index, edge bifurcation, and NLS benchmarks

```@docs
KreinIndexVerdict
EdgeBifurcationResult
hamiltonian_krein_index
edge_bifurcation_analysis
nls_soliton_system
perturbed_nls_edge_system
```
