# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using MaslovEvans

# The six Fourier modes of the ring shift the scalar growth rates down.
hq_weights = fill(1/8, 6)
hq_shifts = [0, 1, 1, 3, 3, 4] / 8
hq_predicted = sort([v - g for g in hq_shifts for v in (-3, 0, 5)])
hq_rates = coupled_rd_eigenvalues(hq_weights)
@assert maximum(abs, hq_rates - hq_predicted) < 1e-12
hq_morse = count(>(0), hq_predicted)
@assert hq_morse == 6 && count(iszero, hq_predicted) == 1
println("The six positive growth rates are ", filter(>(0), hq_predicted), ".")
println("One translation mode gives a predicted index of ", hq_morse + 1/2, ".")
##
hq_ring = coupled_rd_system(hq_weights)
hq_mode = maslov_index(hq_ring, 0.0; L = 12, steps = 480)
@assert hq_mode.method == :qr && hq_mode.straddled
@assert hq_mode.eigenvalue_multiplicity == 1 && hq_mode.parity_ok
@assert hq_mode.maslov_index == hq_morse + 1/2
@assert hq_mode.lagrangian_defect < 1e-11
println("The solver chose ", hq_mode.method, " and found index ",
        hq_mode.maslov_index, ".")
println("The Lagrangian defect stays below 1e-11 across the ring pulse.")
##
# Keep QR but change the step that precedes it.
hq_pulse = kdv7_system(:sech6_sech4)
hq_trial(method) = maslov_evans_qr(hq_pulse, -0.05; L = 90, steps = 600,
                                   integrator = method)
hq_rk = hq_trial(:rk4)
@assert hq_rk.orthogonality_defect < 1e-11
@assert hq_rk.lagrangian_defect > 1e-9
println("The orthogonality defect stays below 1e-11 after explicit RK4.")
println("The Lagrangian defect reaches ",
        round(hq_rk.lagrangian_defect; sigdigits = 2), ".")

# Every line returns to itself under the identity map.
hq_neutral = HamiltonianSpatialSystem(1, (x, z) -> zeros(2, 2); period = 1.0)
hq_stall = periodic_maslov_index(hq_neutral, 0.0;
                                 steps_per_period = 20, max_periods = 4)
@assert !hq_stall.hyperbolic && !hq_stall.converged
@assert hq_stall.collinearity_residual > 1e-8
println("Independent starts give converged = ", hq_stall.converged, ".")
##
hq_mid = hq_trial(:midpoint)
hq_lie = hq_trial(:stiefel_rkmk4)
@assert hq_mid.maslov_index == hq_lie.maslov_index == 1
hq_defects = [hq_mid.lagrangian_defect, hq_lie.lagrangian_defect]
@assert maximum(hq_defects) < 1e-13
println("Midpoint and Stiefel stepping both keep the Lagrangian defect below 1e-13.")

# Retrieve each wave by its own period, keeping the spectral parameter fixed.
hq_waves = kdv_cnoidal_system.([0.9, 0.99, 0.999, 0.9999])
hq_periods = [s.period for s in hq_waves]
hq_family(P) = hq_waves[findfirst(==(P), hq_periods)]
hq_limit = periodic_to_solitary_limit(hq_family, hq_periods, -0.5)
@assert all(r -> r.hyperbolic && r.converged, hq_limit.results)
@assert all(<(0), diff(hq_limit.wavenumbers))
@assert hq_limit.maslov_indices == [1, 1, 1, 1] && hq_limit.converged_limit == 1
println("The wavenumbers are ", round.(hq_limit.wavenumbers; digits = 3), ".")
println("The corresponding periodic indices are ", hq_limit.maslov_indices, ".")
##
# Opposite tanh tilts give unequal far fields in coordinates (u, v, u', v').
hq_block(a, b) = [a 0 0 0; 0 b 0 0; 0 0 1 0; 0 0 0 1]
hq_front = HamiltonianSpatialSystem(2, (x, z) ->
    hq_block(z-1 + 6sech(x+1)^2 - tanh(x)/4, z-1 + 2sech(x-1)^2 + tanh(x)/4);
    C_minus = z -> hq_block(z-0.75, z-1.25),
    C_plus = z -> hq_block(z-1.25, z-0.75))
hq_base = front_maslov_index(hq_front, 0.5; L = 12, steps = 960)
hq_fine = conjugate_points(hq_front, 0.5; L = 12, steps = 1920,
                           reference = :stable_plus)
hq_points = hq_base.conjugate_points
hq_locations = [p.x for p in hq_points]
hq_signs = [p.sign for p in hq_points]
@assert maximum(abs, diff(hq_base.subangle_paths; dims = 2)) < pi/2
@assert maximum(abs, hq_locations - [p.x for p in hq_fine.conjugate_points]) < 0.0005
@assert hq_signs == [1, 1, 1] && all(p -> p.multiplicity == 1, hq_points)
@assert hq_base.maslov_index == hq_fine.maslov_index == sum(hq_signs)
# The stable direction in channel j is proportional to (1, -sqrt(a)).
function hq_form(x, j)
    a = -hq_front.C_plus(0.5)[j, j]
    return 2 * (hq_front.C(x, 0.5)[j, j] + a) / (1 + a)
end
@assert [p.subangle_index for p in hq_points] == [1, 1, 2]
@assert all(p -> p.quadratic_slope ≈ hq_form(p.x, p.subangle_index), hq_points)
println("The crossings are at x = ", round.(hq_locations; digits = 4),
        " with signs ", hq_signs, " and index ", hq_fine.maslov_index, ".")
hq_slopes = [p.quadratic_slope for p in hq_points]
println("The crossing slopes are ", round.(hq_slopes; digits = 3), ".")
println("Record dimensionless x and lambda, the right stable reference,")
println("the subangles in radians, both defects and the mesh refinement check.")
