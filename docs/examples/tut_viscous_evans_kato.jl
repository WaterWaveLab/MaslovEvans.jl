# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using MaslovEvans
using DoubleFloats: Double64
using LinearAlgebra: norm

# The integrated Burgers modes are sech(x) exp(±2x) at growth rate 3.
# Their columns at zero are (1, ±2). The limiting amplitudes are (2, ±6).
function vk_burgers(T)
    shock = viscous_burgers_shock_system(T(2), T(-2); nu = T(1))
    vk_exact(z) = burgers_shock_evans_exact(z; u_left = T(2), u_right = T(-2), nu = T(1))
    @assert vk_exact(T(0)) == -2 && vk_exact(T(3)) == -4
    # Divide the spatial equation by w to check w′/w and w″/w away from zero.
    x = T(1) / 2
    for a in (-2, 2)
        slope = a - tanh(x)
        state = shock.A(x, T(3)) * T[1, slope]
        @assert abs(state[2] - (slope^2 - sech(x)^2)) < 32eps(T)
    end
    loop = circle_contour(T(3), T(1); n_points = 16)
    @assert all(z -> real(vk_exact(z)) < 0, loop)
    println("Burgers in ", T, " gives D(0) = -2, D(3) = -4 and a loop in the left half-plane.")
    return shock
end
vk_shock = vk_burgers(Float64)
vk_burgers(Double64)
vk_shot = evans_continuous_orth(vk_shock, 3.0; L = 12.0, steps = 400,
    left_init = reshape([2.0, 6.0], 2, 1), right_init = reshape([2.0, -6.0], 2, 1))
@assert vk_shot.converged && abs(vk_shot.value + 4) < 1e-8
println("The shooting error at growth rate 3 is ", round(abs(vk_shot.value + 4); sigdigits = 2), ".")
##
# Compare methods at one point away from any zero, in the same normalization.
vk_slow = good_boussinesq_system(0.4)
vk_fast = good_boussinesq_system(0.6)
vk_z = 0.25 + 0.1im
function vk_compare(sys, speed, z)
    reference = evans_compound(sys, z; L = 10.0, steps = 300)
    @assert reference.converged && !iszero(reference.value)
    for variant in (:drury, :davey, :bridges_reich, :polar)
        shot = evans_continuous_orth(sys, z; variant, L = 10.0, steps = 300)
        relative = abs(shot.value / reference.value - 1)
        @assert shot.converged && relative < 1e-5 && shot.stiefel_defect < 1e-7
        println("Speed ", speed, "  ", rpad(string(variant), 14),
                " relative difference ", round(relative; sigdigits = 3))
    end
end
vk_compare(vk_slow, 0.4, vk_z)
vk_compare(vk_fast, 0.6, vk_z)
##
# Keep the nodes fixed so that only the choice of basis changes.
vk_loop = circle_contour(0.8, 0.4; n_points = 20)
vk_raw = evans_contour(vk_shock, vk_loop; kato = false, adaptive_refine = false,
                       L = 9.0, steps = 160)
vk_path = kato_track_subspace(vk_shock.A_minus, vk_loop; side = :unstable)
vk_closure = norm(last(vk_path.right_bases) - first(vk_path.right_bases))
vk_tracked = evans_contour(vk_shock, vk_loop; kato = true, adaptive_refine = false,
                           L = 9.0, steps = 160)
@assert !vk_raw.reliable && vk_raw.max_phase_jump > 0.35
@assert vk_path.analytic_defect < 1e-10 && vk_closure < 1e-8
@assert vk_tracked.reliable && vk_tracked.winding_number == 0
println("Independent frames give reliable = ", vk_raw.reliable,
        " and a maximum phase jump of ", round(vk_raw.max_phase_jump; digits = 2), " rad.")
println("Kato transport closes within 1e-8 and gives W = 0 with a maximum jump of ",
        round(vk_tracked.max_phase_jump; sigdigits = 2), " rad.")

# Keep the spatial mesh fixed when moving the far boundaries.
function vk_polish(sys, L, density = 64)
    result = only(evans_zeros(sys, 0.155; method = :secant, L, steps = density * L))
    @assert result.converged && abs(imag(result.root)) < 1e-9
    return real(result.root)
end
vk_short = vk_polish(vk_slow, 8)
vk_long = vk_polish(vk_slow, 16)
@assert abs(vk_short - 0.1554314) < 1e-7 && abs(vk_long - 0.1558845) < 1e-7
@assert vk_long - vk_short > 4e-4
println("The root moves from ", round(vk_short; digits = 8), " at L = 8 to ",
        round(vk_long; digits = 8), " at L = 16.")
##
# Count before accepting the root. The circle lies in the open right half-plane.
vk_circle = circle_contour(0.16, 0.05; n_points = 32)
vk_counts = [evans_contour(sys, vk_circle; kato = true, L = 16.0, steps = 512)
             for sys in (vk_slow, vk_fast)]
@assert all(w -> w.reliable && w.min_modulus > 0 && w.max_phase_jump <= 0.35, vk_counts)
@assert [w.winding_number for w in vk_counts] == [1, 0]
vk_refined = vk_polish(vk_slow, 16, 128)
vk_extended = vk_polish(vk_slow, 24)
@assert abs(vk_long - 0.16) < 0.05 && abs(vk_long - vk_extended) < 1e-8
@assert abs(vk_refined - vk_long) < 1e-7
println("Both counts are reliable. The slow wave gives W = 1 and the fast wave gives W = 0.")
println("Halving the mesh spacing gives ", round(vk_refined; digits = 8), " at L = 16.")
println("Extending to L = 24 at the original spacing changes the root by ",
        round(abs(vk_extended - vk_long); sigdigits = 2), ".")
##
# A positive shift avoids the neutral far-field spatial mode at the origin.
vk_half = semicircle_contour(1.0; shift = 0.05, n_arc = 24, n_imag = 16)
vk_exclusion = evans_contour(vk_shock, vk_half; kato = true, L = 12.0, steps = 240)
@assert first(vk_half) == last(vk_half) && minimum(real, vk_half) >= 0.05
@assert vk_exclusion.reliable && vk_exclusion.winding_number == 0
@assert vk_exclusion.min_modulus > 0 && vk_exclusion.max_phase_jump <= 0.35
println("The shifted Burgers half-disc gives W = 0. Its minimum sampled modulus is ",
        round(vk_exclusion.min_modulus; sigdigits = 4), ".")
println("Use length 1/k and time 1/(nu k^2). Check orientation, closure, modulus, phase jumps and L.")
