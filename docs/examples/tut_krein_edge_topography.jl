# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using MaslovEvans

# The focusing cubic NLS amplitude operator has one negative direction.
ke_plus = poschl_teller_system(2; c = 1.0)
ke_zero = maslov_index(ke_plus, 0.0)
ke_n = Int(ke_zero.maslov_index - 0.5)
ke_stable = hamiltonian_krein_index(ke_n, -2.0)
ke_odd = hamiltonian_krein_index(ke_n, 2.0)
@assert ke_zero.straddled && ke_n == 1
@assert ke_stable.k_ham == 0 && ke_stable.classification === :zero_index
@assert ke_odd.k_ham == 1 && ke_odd.is_odd_unstable
println("Morse count = ", ke_n, ", indices for D = -2 and +2 are ",
        (ke_stable.k_ham, ke_odd.k_ham))
##

# The signed exponent distinguishes a decaying tail from a growing one.
ke_family(e) = perturbed_nls_edge_system(1.0, e)
ke_eps = [-0.1, -0.03, 0.0, 0.03, 0.1]
ke_edge = edge_bifurcation_analysis(ke_family, 1.0;
    branch_sign = -1, eps_values = ke_eps)
ke_exact(e) = (sqrt(9 + 4e) - 3) / 2
@assert abs(ke_edge.predicted_slope - 1/3) < 1e-8
@assert maximum(abs, ke_edge.gamma_roots - ke_exact.(ke_eps)) < 1e-9
@assert ke_edge.is_genuine_eigenvalue == (ke_eps .> 0)
println("Edge slope = ", round(real(ke_edge.predicted_slope); digits = 8),
        ", bound states at ε = ", ke_eps[ke_edge.is_genuine_eigenvalue])
##

# At the edge the far field loses its splitting. A zero constraint
# independently invalidates the regular Hamiltonian–Krein formula.
ke_failure = try
    maslov_evans_exterior(ke_family(0.0), 1.0)
    :unexpected_success
catch ke_error
    ke_error isa MaslovEvansError || rethrow()
    ke_error.reason
end
ke_singular = hamiltonian_krein_index(ke_n, 0.0)
@assert ke_failure === :non_hyperbolic
@assert ke_singular.classification === :singular
println("Direct shooting and constraint checks returned ",
        (ke_failure, ke_singular.classification))
##

# Recover the threshold in γ. Check the forced-KdV thresholds by rotation.
ke_threshold = edge_bifurcation_analysis(ke_family, 1.0;
    branch_sign = -1, eps_values = [0.0])
@assert abs(ke_threshold.evans_at_branch) < 1e-9
ke_flow = forced_kdv_critical_lengths(1.2, -0.3, 10)
ke_lengths = ke_flow.critical_lengths
ke_table = [2.36823, 3.65133, 5.04097, 6.46378, 7.89555,
            9.32896, 10.7628, 12.1967, 13.6306, 15.0646]
ke_delta = abs.(ke_lengths - ke_table)
@assert findall(>(5e-5), ke_delta) == [4]
@assert round(ke_lengths[4]; digits = 5) == 6.46404
ke_spacing = π / (2sqrt(1.2))
@assert ke_flow.asymptotic_spacing ≈ ke_spacing
@assert abs(last(diff(ke_lengths)) - ke_spacing) < 1e-6
ke_window(l) = maslov_index(forced_kdv_tabletop_system(1.2, -0.3, l),
                           0.0; L = 20.0, steps = 600).maslov_index
ke_indices = ke_window.([3.0, 4.4])
@assert ke_indices == [1, 2]
println("Fourth half-spacing = ", round(ke_lengths[4]; digits = 5),
        ", printed value = ", ke_table[4],
        ", limiting increment = ", round(ke_spacing; digits = 6))
println("Maslov counts at L = 3 and 4.4 are ", Int.(ke_indices))
##

# Return to the amplitude operator in the same dimensionless x and λ.
# Both Dirichlet frames span the derivative axis. The box radius is 12.
# Check that λ denotes energy here, while γ is an inverse length.
# The forced wave uses a half-spacing L and a dimensionless Froude number.
ke_dir = [0.0; 1.0;;]
ke_box = SturmLiouvilleProblem(1, ke_plus.C, -12.0, 12.0, ke_dir, ke_dir)
ke_shot = sturm_liouville_eigenvalues(ke_box, -3.5, 0.5;
    n_scan = 8, steps = 600)
ke_bound = poschl_teller_eigenvalues(2; c = 1.0)
@assert length(ke_shot.eigenvalues) == 2
@assert maximum(abs, ke_shot.eigenvalues - ke_bound) < 1e-7
println("Dirichlet eigenvalues = ", round.(ke_shot.eigenvalues; digits = 7),
        ", whole-line values = ", ke_bound)
