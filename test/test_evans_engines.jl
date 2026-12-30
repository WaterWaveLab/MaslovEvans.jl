# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using MaslovEvans
using DoubleFloats: Double64
using LinearAlgebra: I, norm, det

# These problems deliberately use their own coefficient matrices and
# analytic answers so changes in the benchmark constructors cannot mask errors.

# The transmission coefficient in Kapitula and Promislow (2013), Section
# 9.3.2, equations (9.3.9)–(9.3.12), reduces to (μ−1)/(μ+1) for depth two.
function _ee_poschl()
    C(x, z) = [z-1+2sech(x)^2 0; 0 1]
    return HamiltonianSpatialSystem(1, C; C_minus = z -> [z-1 0; 0 1])
end

function _ee_transmission(z)
    μ = sqrt(1 - z)
    return (μ - 1)/(μ + 1)
end

# The constant orthogonal rotation of one well and one free channel has
# the same normalized determinant as the scalar problem.
function _ee_coupled()
    function block(v, z)
        a = z - 1 + v
        return [a v 0 0; v a 0 0; 0 0 1 0; 0 0 0 1]
    end
    return HamiltonianSpatialSystem(2, (x, z) -> block(sech(x)^2, z);
                                    C_minus = z -> block(zero(z), z))
end

# The integrated shock in Zumbrun (2011), Bressan2011, Section 4.1,
# has w = sech(x) exp(±μx) for half jump two and unit viscosity.
# Each leading exponential has coefficient two at the corresponding end.
function _ee_burgers()
    return GeneralSpatialSystem(2, (x, z) -> [0 1; z -2tanh(x)];
        A_minus = z -> [0 1; z 2], A_plus = z -> [0 1; z -2],
        k_unstable = 1, k_stable = 1)
end

# The last row is equation (37) of Humpherys and Zumbrun (2006).
# Here the two derivatives follow by differentiating equation (35).
function _ee_boussinesq(s)
    d = 1 - s*s
    k = sqrt(d)/2
    function matrix(z, u, du, ddu)
        return [0 1 0 0; 0 0 1 0; 0 0 0 1; (-z*z-2ddu) (2s*z-4du) (d-2u) 0]
    end
    function A(x, z)
        t = tanh(k*x)
        u = 3d*sech(k*x)^2 / 2
        return matrix(z, u, -2k*t*u, 2k*k*(3t*t-1)*u)
    end
    far(z) = matrix(z, zero(z), zero(z), zero(z))
    return GeneralSpatialSystem(4, A; A_minus = far, k_unstable = 2, k_stable = 2)
end

# A similarity rotates the Jordan block J(z) and the stable block N.
# The unstable eigenvalues 2 ± √z coalesce at zero. The moving plane
# has the exact parallel frame [I; zI]/√(1+z²) throughout the disk.
function _ee_collision(z)
    J = [2 1; z 2]
    N = [-1 0; 0 -2]
    B = z*(J-N)
    return [(J+z^2*N) B; B (N+z^2*J)] / (1+z^2)
end

function _ee_frame(z)
    E = Matrix{typeof(z)}(I, 2, 2)
    return vcat(E, z*E) / sqrt(1 + z*z)
end

# The left growing mode is (f,1) and the right decaying mode is (0,1).
# Midpoint integration samples only the interiors of the two half intervals.
# The determinant is f up to a constant Kato normalization.
function _ee_interface(f)
    left(z) = [-1 2f(z); 0 1]
    right(z) = [one(z) 0; 0 -1]
    return GeneralSpatialSystem(2, (x, z) -> x < 0 ? left(z) : right(z);
                                A_minus = left, A_plus = right)
end

function _ee_kato_checks(T)
    c = circle_contour(zero(T), one(T)/5; n_points = 16)
    points = vcat(zero(eltype(c)), c, zero(eltype(c)))
    p = kato_track_subspace(_ee_collision, points; k_expected = 2)
    q = kato_track_subspace(_ee_collision, points; side = :stable, method = :discrete)
    @test p isa KatoBasisPath{T}
    @test q.side == :stable
    @test p.analytic_defect < 200eps(T)
    @test maximum(j -> norm(p.projections[j] + q.projections[j] - I),
                  eachindex(points)) < 500eps(T)
    @test maximum(j -> norm(p.left_bases[j] * p.right_bases[j] - I),
                  eachindex(points)) < 200eps(T)
    @test maximum(j -> norm(p.right_bases[j] * p.left_bases[j] - p.projections[j]),
                  eachindex(points)) < 500eps(T)
    initial = p.right_bases[1][1:2, :]
    @test maximum(j -> norm(p.right_bases[j] - _ee_frame(points[j]) * initial),
                  eachindex(points)) < 2000eps(T)
    @test norm(p.right_bases[end] - p.right_bases[1]) < 1500eps(T)
    @test abs(det(p.left_bases[1] * p.right_bases[end]) - 1) < 2000eps(T)
    @test maximum(j -> norm(q.right_bases[j] - q.projections[j] * q.right_bases[j-1]),
                  2:length(points)) < 200eps(T)
    @test abs(p.gamma_factors[end]-1) < 2000eps(T)
end

function _ee_shooting_checks(T)
    z = complex(one(T)/4, one(T)/8)
    d = _ee_transmission(z)
    sys = _ee_poschl()
    threshold = max(50eps(T), T(2)/10^7)
    for variant in (:drury, :davey, :bridges_reich, :polar)
        r = evans_continuous_orth(sys, z; L = 10, steps = 200, variant)
        @test r isa EvansEvaluation{T}
        @test r.converged && r.method == :continuous_orth
        @test abs(r.value - d) < threshold
        @test iszero(r.log_scale)
        @test r.stiefel_defect < max(100eps(T), T(1)/10^6)
    end
    w = evans_function(sys, z; L = 10, steps = 200, method = :compound)
    @test w.method == :compound && w.k_unstable == w.k_stable == 1
    @test abs(w.value - d) < threshold
    coarse = evans_function(sys, z; L = 10, steps = 100)
    fine = evans_symplectic(sys, z; L = 10, steps = 200)
    @test coarse.method == :symplectic
    @test 3 < abs(coarse.value - d) / abs(fine.value - d) < 5
    @test abs(fine.value - d) < T(2)/10^4
    @test fine.stiefel_defect < 100eps(T)
    @test fine.symplectic_defect < 100eps(T)
    @test abs(evans_compound(sys, z; L = 10, steps = 200, match_x = T(1)/4).value - d) < threshold
    @test abs(evans_continuous_orth(sys, z; L = 10, steps = 200,
                                    match_x = -one(T)/4).value - d) < threshold

    # The symplectic determinant uses a transpose even at nonreal z.
    coupled = _ee_coupled()
    gram = evans_symplectic(coupled, z; L = 10, steps = 200)
    @test gram.k_stable == gram.k_unstable == 2
    @test abs(gram.value - d) < T(5)/10^4
    @test gram.symplectic_defect < 300eps(T)
    @test gram.stiefel_defect < 150eps(T)
    @test abs(evans_symplectic(coupled, z; L = 10, steps = 200,
                                integrator = :rk4).value - d) < max(200eps(T), T(2)/10^6)

    μ = sqrt(1+z)
    U = reshape([2, 2*(1+μ)], 2, 1)
    S = reshape([2, -2*(1+μ)], 2, 1)
    shock = _ee_burgers()
    opts = (; L = 10, steps = 180, left_init = U, right_init = S)
    for variant in (:drury, :davey, :bridges_reich, :polar)
        r = evans_function(shock, z; opts..., variant, damping = one(T), integrator = :dp54)
        @test r.method == :continuous_orth
        @test abs(r.value + 2μ) < max(500eps(T), T(2)/10^7)
    end
    @test abs(evans_compound(shock, z; opts..., integrator = :dp54).value - 2μ) <
          max(500eps(T), T(2)/10^7)
    # The determinant retains the complex scale and orientation of initial data.
    r = evans_continuous_orth(shock, z; opts..., left_init = im * U, right_init = 3S)
    @test abs(r.value + 6im*μ) < max(1000eps(T), T(2)/10^6)
end

function _ee_boussinesq_checks(T)
    path = circle_contour(T(16)/100, one(T)/20; n_points = 12)
    for (s, count) in ((T(2)/5, 1), (T(3)/5, 0))
        sys = _ee_boussinesq(s)
        for method in (:compound, :continuous_orth)
            w = evans_contour(sys, path; method, L = 8, steps = 120, max_phase_jump = T(3)/4)
            @test w isa WindingResult{T}
            @test w.winding_number == count
            @test abs(w.raw_winding - count) < max(500eps(T), T(1)/10^8)
            @test w.reliable && w.min_modulus > 0
            @test w.max_phase_jump < T(3)/4
        end
        z = complex(one(T)/4, one(T)/8)
        ref = evans_compound(sys, z; L = 8, steps = 160)
        pol = evans_continuous_orth(sys, z; L = 8, steps = 160, variant = :polar)
        @test abs(pol.value-ref.value) < max(10eps(T), T(2)/10^7)
        @test pol.stiefel_defect < 200eps(T)
    end
    # Ledoux, Malham and Thümmler (2010), Table 1, use the same interval.
    sys = _ee_boussinesq(T(2)/5)
    r = only(evans_zeros(sys, T(15)/100; L = 8, steps = 256, method = :secant))
    @test r isa EvansRootResult{T} && r.precision_type === T
    @test r.converged && r.multiplicity == 1
    @test abs(r.root - T(15543141)/10^8) < max(300eps(T), T(2)/10^7)
    @test abs(r.evans_value) < max(2eps(T), T(1)/10^12)
end

function _ee_roots_checks(T)
    opts = (; L = 1, steps = 2, integrator = :midpoint)
    pair = _ee_interface(z -> (z-1)^2 + one(z)/4)
    guesses = (T(3)/4, T(3)/4)
    roots = evans_zeros(pair, guesses; opts...)
    @test length(roots) == 2
    @test all(r -> r.converged && r.method == :muller && r.multiplicity == 1, roots)
    @test abs(roots[1].root - conj(roots[2].root)) < 20sqrt(eps(T))
    @test abs(abs(imag(roots[1].root)) - one(T)/2) < 20sqrt(eps(T))
    @test abs(real(roots[1].root)-1) < 20sqrt(eps(T))
    same = evans_zeros(pair, collect(guesses); opts..., deflate = false)
    @test same[1].root == same[2].root
    repeated = _ee_interface(z -> (z-1)^2)
    r = only(evans_zeros(repeated, T(9)/10; opts...))
    @test r.converged && r.multiplicity == 2
    @test abs(r.root-1) < 20sqrt(eps(T))
    @test !only(evans_zeros(pair, T(3)/4; opts..., maxiter = 0)).converged
end

function _ee_contour_checks(T)
    a = one(T)/4
    d = semicircle_contour(one(T); shift = a, n_arc = 10, n_imag = 5)
    r = rectangle_contour(-a, a, -a, a; n_per_side = 5)
    c = circle_contour(0, a; n_points = 8)
    b = bromwich_contour(a, one(T); n_points = 5)
    @test all(x -> eltype(x) === Complex{T}, (d, r, c, b))
    @test length(d) == 16 && d[1] == d[end] && minimum(real, d) == a
    @test length(r) == 21 && r[1] == r[end]
    @test length(c) == 9 && c[1] == c[end]
    @test length(b) == 5 && b[1] == a-im && b[end] == a+im
    sys = _ee_interface(identity)
    opts = (; steps = 2, L = 1, integrator = :midpoint)
    w = evans_contour(sys, c; opts...)
    @test w.winding_number == 1 && w.reliable
    @test w.refinements > 0 && length(w.contour) > length(c)
    @test evans_contour(sys, reverse(r); opts...).winding_number == -1
    @test !evans_contour(sys, b; opts...).reliable
    @test !evans_contour(sys, c; opts..., adaptive_refine = false).reliable
    zero_path = rectangle_contour(0, a, -a, a; n_per_side = 2)
    @test !evans_contour(sys, zero_path; opts..., max_refinements = 0).reliable
end

function _ee_scaling_checks(T)
    z = complex(zero(T))
    flat = HamiltonianSpatialSystem(1, (x, z) -> [-one(z) 0; 0 1])
    for integrator in (:midpoint, :rk4, :dp54)
        r = evans_symplectic(flat, z; L = 10, steps = 100, integrator)
        @test abs(r.value - 1) < 1500eps(T)
    end
    # Every entry is representable, although their determinant is not.
    h = exp(log(floatmax(T)) * 3/4)
    flat2 = GeneralSpatialSystem(2, (x,z) -> [one(z) 0; 0 -1])
    for scale in (h, inv(h))
        U = reshape(Complex{T}[im*scale,0], 2, 1)
        S = reshape(Complex{T}[0,scale], 2, 1)
        r = evans_continuous_orth(flat2, z; L = 1, steps = 4, left_init = U, right_init = S)
        @test isfinite(r.value) && r.value ≈ im
        @test isfinite(r.log_scale) && real(r.log_scale) ≈ 2log(scale)
    end
end

function _ee_validation_checks()
    sys = _ee_poschl()
    bad = GeneralSpatialSystem(2, (x,z) -> [one(z) 0; 0 1])
    @test_throws MaslovEvansError evans_function(bad, 0.1)
    @test_throws MaslovEvansError evans_compound(sys, 1.0)
    @test_throws DimensionMismatch evans_symplectic(sys, 0.0; left_init = ones(2, 2))
    @test_throws MaslovEvansError evans_continuous_orth(sys, 0.0; right_init = zeros(2, 1))
    @test_throws ArgumentError evans_continuous_orth(sys, 0.0; variant = :unknown)
    @test_throws ArgumentError evans_continuous_orth(sys, 0.0; damping = -1)
    @test_throws ArgumentError evans_symplectic(sys, 0.0; match_x = 20)
    @test_throws ArgumentError evans_compound(sys, 0.0; steps = 0)
    @test_throws ArgumentError evans_function(bad, 0.0; method = :symplectic)
    @test_throws ArgumentError evans_function(sys, 0.0; integrator = :bogus)
    @test_throws ArgumentError evans_zeros(sys, 0.0; method = :bogus)
    @test_throws ArgumentError evans_zeros(sys, 0.0; tol = 0)
    @test_throws ArgumentError kato_track_subspace(_ee_collision, Float64[])
    @test_throws MaslovEvansError kato_track_subspace(_ee_collision, [0.0]; k_expected = 1)
    @test_throws MaslovEvansError kato_track_subspace(z -> [z 0; 0 -1], [-1.0, 1.0]; side = :stable)
    @test_throws ArgumentError circle_contour(0, -1)
    @test_throws ArgumentError semicircle_contour(1; n_arc = 1)
    @test_throws ArgumentError rectangle_contour(1, 0, -1, 1)
    @test_throws ArgumentError bromwich_contour(0, 1; n_points = 1)
    @test_throws ArgumentError evans_contour(sys, [0.0])
    @test_throws ArgumentError evans_contour(sys, [0.0, 0.1]; max_phase_jump = 0)
    @test_throws ArgumentError evans_contour(sys, [0.0, 0.1]; left_init = ones(2, 1))
end

@testset "Evans shooting and spectral continuation" begin
    for T in (Float32, Float64, Double64, BigFloat)
        @testset "Spectral checks in $T" begin
            _ee_kato_checks(T)
            _ee_shooting_checks(T)
            _ee_boussinesq_checks(T)
            _ee_roots_checks(T)
            _ee_contour_checks(T)
            _ee_scaling_checks(T)
        end
    end
    @testset "A five-dimensional split and a displaced matching point" begin
        # The scalar disturbance acts only on the two-form from the left.
        # Its integrated growth makes an independent check on the origin
        # of the spatial clock and the two-form with three-form pairing.
        A(x,z) = [1+z*sech(x)^2 0 0 0 0; 0 2 0 0 0; 0 0 -1 0 0;
                  0 0 0 -2 0; 0 0 0 0 -3]
        sys = GeneralSpatialSystem(5, A; A_minus = z -> A(0, zero(z)), k_unstable = 2)
        z, x = 0.3 + 0.4im, 0.7
        exact = exp(z*(tanh(x)+tanh(6.0)))
        d = evans_compound(sys, z; L = 6, match_x = x, steps = 150)
        @test d.k_unstable == 2 && d.k_stable == 3
        @test abs(d.value - exact) < 1e-7
        @test abs(evans_continuous_orth(sys, z; L = 6, match_x = x, steps = 150).value - exact) < 1e-7
    end
    @testset "Invalid inputs and loss of hyperbolicity" begin
        _ee_validation_checks()
    end
end
