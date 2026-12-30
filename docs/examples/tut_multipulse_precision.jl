# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using MaslovEvans
using DoubleFloats: Double64
using Printf: @printf

# The transverse rates are -3 - 2p, -2p and 5 - 2p.
mp_crossings = [-1.5, 0.0, 2.5]
mp_exact(p) = coupled_rd_transversality_exact(p; normalization = :unit)
mp_probes = [-1.75, -1.0, 0.5, 3.0]
mp_signs = Int.(sign.(mp_exact.(mp_probes)))
@assert all(iszero, mp_exact.(mp_crossings))
@assert mp_signs == [1, -1, 1, -1]
@assert all(p -> count(iszero, coupled_rd_eigenvalues([p])) == 2, mp_crossings)
println("The extra zero mode occurs at p = ", mp_crossings, ".")
println("The signs from left to right are ", mp_signs, ". Each crossing flips parity.")
##
# A single jump gives the midpoint of the indices on either side of zero.
function mp_sides(sys, L, steps)
    sides = [maslov_evans_qr(sys, z; L, steps, integrator = :rk4) for z in (-0.001, 0.001)]
    @assert all(r -> r.parity_ok, sides)
    lo, hi = [r.maslov_index for r in sides]
    @assert abs(lo - hi) == 1
    return (lo + hi) / 2
end

# The phase-space tangent contains both the first and second derivatives.
function mp_verify(weights)
    n = max(2, length(weights))
    function mp_tangent(x)
        v = sech(x)^2
        return vcat(fill(-2v * tanh(x), n), fill(4v - 6v^2, n))
    end
    sys = coupled_rd_system(weights)
    rates = coupled_rd_eigenvalues(weights)
    @assert count(z -> abs(z) <= 0.001, rates) == 1
    index = mp_sides(sys, 12.0, 300)
    @assert index == count(>(0), rates) + 0.5
    result = verify_maslov_parity(sys, mp_tangent; L = 12.0, steps = 240, maslov_at_zero = index)
    relative = abs(result.invariant_T / mp_exact(weights) - 1)
    @assert result.is_transverse && result.parity_consistent
    @assert result.x_invariance_defect < 1e-6 && relative < 1e-5
    println("Couplings ", weights, "  sign ", result.sign_T, "  index ", result.maslov_at_zero,
            "  relative difference ", round(relative; sigdigits = 2))
    return result
end
mp_ps = [-1.0, -0.4, 0.5, 1.5, 3.0]
mp_scan = [mp_verify([p]) for p in mp_ps]
mp_events = detect_homoclinic_bifurcation(mp_ps, [r.invariant_T for r in mp_scan],
    [r.maslov_at_zero for r in mp_scan]; symmetric = true)
mp_brackets = [e.param_bracket for e in mp_events]
@assert mp_brackets == [(-0.4, 0.5), (1.5, 3.0)]
@assert all(e -> e.kind == :pitchfork, mp_events)
println("The symmetric branch has pitchfork candidates in ", mp_brackets, ".")
mp_verify([0.6, 1.1, 0.4])
##
# Cut the same oscillatory wave at different distances from its centre.
mp_P = -1.5
mp_pulse = kawahara_solitary_profile(mp_P; L = 35.0, N = 512)
mp_hessian = kawahara_hamiltonian_system(mp_P; profile = mp_pulse)
mp_count(sys, L) = maslov_index(sys, 0.0; method = :qr, integrator = :rk4, L, steps = 25L)
mp_short = mp_count(mp_hessian, 18)
@assert !mp_short.straddled && mp_short.maslov_index == 1.0
@assert abs(mp_pulse(18.0)) > 1e-3
println("At L = 18 the index is ", mp_short.maslov_index, " and straddled = ",
        mp_short.straddled, ". The tail is still ", round(mp_pulse(18.0); sigdigits = 3), ".")

# Hold the Fourier box fixed and test the differential equation in the tail.
function mp_tail(T)
    f = kawahara_solitary_profile(T(mp_P); c = T(1), L = T(30), N = 512)
    mp_defect(x) = abs(f(x, 4) - T(mp_P) * f(x, 2) + f(x) - f(x)^2)
    tail = maximum(mp_defect, T.(24:29))
    @printf("The largest sampled tail defect in %s is %.1e.\n", T, Float64(tail))
    return (; tail, residual = f.residual)
end
mp_double = mp_tail(Float64)
mp_extended = mp_tail(Double64)
@assert mp_double.tail > 1e-18 && mp_extended.tail < Double64(1e-25)
@assert mp_double.residual > 1e-18
##
# Retain the original mesh spacing while the integration interval expands.
mp_recovered = [mp_count(mp_hessian, L) for L in (28, 35)]
@assert all(r -> r.straddled && r.maslov_index == 1.5, mp_recovered)
@assert mp_extended.residual < Double64(1e-25)
@printf("The index is 1.5 at L = 28 and 35. The Double64 Fourier residual is %.1e.\n",
        Float64(mp_extended.residual))

function mp_train(codes)
    f = kawahara_multipulse_profile(mp_P, codes; L = 45.0, N = 1024)
    sys = kawahara_hamiltonian_system(mp_P; profile = f)
    predicted = multipulse_maslov_formula(codes)
    measured = mp_sides(sys, 35.0, 875)
    @assert measured == predicted.maslov_at_zero
    println("Train ", predicted.n_pulses, "(", join(codes, ","), ") gives index ",
            measured, " with ", predicted.n_even, " even gaps.")
    return f
end
mp_one, mp_two, mp_mixed = mp_train([1]), mp_train([2]), mp_train([1, 2])
mp_distances = [only(diff(f.centers)) for f in (mp_one, mp_two)]
mp_curvature(h) = gorshkov_ostrovsky_interaction(mp_pulse, -18:h:18, mp_distances;
    pulse_codes = [1, 2]).interaction_curvature
mp_bend = mp_curvature(0.05)
@assert mp_bend[1] > 0 > mp_bend[2]
@assert maximum(abs, mp_bend - mp_curvature(0.1)) < 1e-6
println("The overlap curvatures at the two initial gaps are ", round.(mp_bend; sigdigits = 4), ".")
##
# The reflected spectral equation has two growing and three decaying modes.
mp_spec = kawahara_spectral_system(mp_P; profile = mp_two)
mp_prediction = multipulse_maslov_formula([2])
@assert mp_prediction.n_even == mp_prediction.predicted_real_unstable == 1
@assert (mp_spec.k_unstable, mp_spec.k_stable) == (2, 3)
mp_comp = evans_compound(mp_spec, 0.3; L = 28.0, steps = 500)
mp_orth = evans_continuous_orth(mp_spec, 0.3; L = 28.0, steps = 500)
mp_difference = abs(mp_comp.value / mp_orth.value - 1)
@assert mp_comp.converged && mp_orth.converged && mp_difference < 1e-3
println("The two Evans methods differ by ", round(mp_difference; sigdigits = 2), " in relative terms.")

mp_trial = [evans_compound(mp_spec, z; L = 28.0, steps = 500).value for z in (0.16, 0.20)]
@assert real(mp_trial[1]) < 0 < real(mp_trial[2]) && maximum(abs ∘ imag, mp_trial) < 1e-10
function mp_root(sys, engine, L, steps)
    r = only(evans_zeros(sys, 0.20; method = :secant, evans_method = engine, L, steps))
    @assert r.converged && 0.16 < real(r.root) < 0.20 && abs(imag(r.root)) < 1e-9
    return real(r.root)
end
mp_coarse = mp_root(mp_spec, :compound, 28.0, 500)
mp_fine = mp_root(mp_spec, :continuous_orth, 32.0, 800)
@assert abs(mp_fine - mp_coarse) < 1e-6
println("The unstable growth rate for 2(2) is ", round(mp_fine; digits = 7), " in scaled inverse time.")
println("Check both half-lengths, Fourier resolution, working precision and the temporal sign convention.")
