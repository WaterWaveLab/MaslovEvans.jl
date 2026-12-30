# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using MaslovEvans

# The three factors vanish at mu = 3, 2, 1, respectively.
mm_well = poschl_teller_system(3; c = 2.0)
mm_levels = [-5, 0, 3]
mm_samples = [-6.0, -2.0, 1.5, 3.5]
mm_prediction = [count(<(z), mm_levels) for z in mm_samples]
@assert mm_prediction == [0, 1, 2, 3]
@assert poschl_teller_eigenvalues(3; c = 2.0) == mm_levels

function mm_check_well(z, predicted)
    mu = sqrt(4 - z)
    exact = (mu-1)*(mu-2)*(mu-3) / ((mu+1)*(mu+2)*(mu+3))
    @assert poschl_teller_evans_exact(z; m = 3, c = 2.0) ≈ exact
    r = maslov_evans_exterior(mm_well, z; L = 12, steps = 600)
    @assert r.maslov_index == predicted && r.parity_ok
    @assert sign(exact) == (-1)^predicted
    return abs(r.evans_value - exact)
end
mm_errors = mm_check_well.(mm_samples, mm_prediction)
@assert maximum(mm_errors) < 1e-6
println("The predicted and measured indices are ", mm_prediction, ".")
println("The largest Evans error is ", round(maximum(mm_errors); sigdigits = 2), ".")
##
# Rescale the independent phase equation by s = sqrt(nu) x.
mm_nu = 0.2
mm_lambda = 0.1
mm_full = lwsw_system(1.0, mm_nu; dim = 6)
mm_pair = lwsw_system(1.0, mm_nu; dim = 4)
mm_phase = poschl_teller_system(1; c = 1.0)
mm_two = maslov_evans_exterior(mm_phase, mm_lambda / (2 * mm_nu);
                              L = 24 * sqrt(mm_nu), steps = 960)
mm_four = maslov_evans_exterior(mm_pair, mm_lambda; L = 24, steps = 960)
mm_six = maslov_evans_exterior(mm_full, mm_lambda; L = 24, steps = 960,
                              check_mono = true)
mm_frame = maslov_evans_qr(mm_full, mm_lambda; L = 24, steps = 960)
@assert mm_six.monotonicity.status == :positive_semidefinite
@assert mm_four.maslov_index == 2 && mm_two.maslov_index == 1
@assert mm_six.maslov_index == mm_four.maslov_index + mm_two.maslov_index
@assert mm_frame.maslov_index == mm_six.maslov_index == 3
@assert all(r -> r.parity_ok, (mm_two, mm_four, mm_six, mm_frame))
mm_gap = abs(mm_frame.evans_value/mm_six.evans_value - 1)
@assert mm_gap < 0.005 && mm_frame.lagrangian_defect < 1e-11
println("The two blocks give ", Int(mm_four.maslov_index), " + ",
        Int(mm_two.maslov_index), " = ", Int(mm_six.maslov_index), ".")
println("The relative Evans difference is ", round(mm_gap; sigdigits = 2), ".")
##
# Reverse the long-wave weight in the coupled block.
mm_mixed = lwsw_system(1.0, 0.21; dim = 4, monotone = false)
mm_sign = check_monotonicity(mm_mixed, [-30.0, 0.0, 30.0], 0.0)
@assert mm_sign.status == :indefinite && !mm_sign.exact_count_valid
mm_nodes = [-0.1, 0.1, 0.3]
mm_scan = [maslov_evans_exterior(mm_mixed, z; L = 30, steps = 1200)
           for z in mm_nodes]
mm_indices = [Int(r.maslov_index) for r in mm_scan]
mm_signs = [Int(sign(r.evans_value)) for r in mm_scan]
@assert mm_indices == [2, 1, 2] && mm_signs == [1, -1, 1]
@assert all(r -> r.parity_ok, mm_scan)
println("The derivative is ", mm_sign.status, ".")
println("The indices are ", mm_indices, " and the Evans signs are ", mm_signs, ".")
##
mm_bound = count_eigenvalues_maslov(mm_mixed, first(mm_nodes), last(mm_nodes);
                                    L = 30, steps = 1200)
@assert !mm_bound.exact && mm_bound.lower_bound == 0
mm_guesses = (mm_nodes[1:2] + mm_nodes[2:3]) / 2
function mm_locate(n)
    roots = evans_zeros(mm_mixed, mm_guesses; method = :secant,
                        evans_method = :compound, L = 30, steps = n)
    @assert all(r -> r.converged && abs(r.evans_value) < 1e-12, roots)
    @assert all(r -> abs(imag(r.root)) < 1e-10, roots)
    values = [real(r.root) for r in roots]
    @assert all(mm_nodes[j] < values[j] < mm_nodes[j+1] for j in 1:2)
    return values
end
mm_coarse = mm_locate(600)
mm_fine = mm_locate(1200)
@assert maximum(abs, mm_fine - mm_coarse) < 1e-6
println("The endpoint lower bound is ", mm_bound.lower_bound,
        " with exact = ", mm_bound.exact, ".")
println("The two resolved zeros are near ", round.(mm_fine; digits = 6), ".")
##
# Keep the nominal spatial step fixed while moving the boundary.
mm_wave = kdv7_system(:sech6_sech4)
mm_lengths = [18, 90]
mm_tails = [abs(mm_wave.profile(L)) for L in mm_lengths]
mm_short, mm_long = [maslov_index(mm_wave, 0.0; L, steps = 40 * L)
                     for L in mm_lengths]
@assert 0.0015 < mm_tails[1] < 0.0016 && mm_tails[2] < 1e-14
@assert !mm_short.straddled && mm_long.straddled
@assert mm_long.maslov_index == 1.5 && mm_long.eigenvalue_multiplicity == 1
@assert mm_long.parity_ok
println("The boundary amplitudes are ", round.(mm_tails; sigdigits = 2), ".")
println("The straddled flag is ", mm_short.straddled, " at L = 18 and ",
        mm_long.straddled, " at L = 90.")
println("The resolved translation mode gives index ", mm_long.maslov_index, ".")
println("Record dimensionless x and lambda, the sign of the spectral weight,")
println("the tail size, parity and the two sides of each proposed zero.")
