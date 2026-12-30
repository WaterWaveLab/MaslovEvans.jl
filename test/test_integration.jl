# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using MaslovEvans
using DoubleFloats: Double64
using LinearAlgebra: norm

@testset "6D KdV7: exterior vs ortho-symplectic QR vs continuous-orth" begin
    for branch in (:sech6_sech4, :sech6)
        sys = kdv7_system(branch)
        c_val = branch === :sech6_sech4 ? 710000 / 2159^2 : 180000 / 769^2
        # Check away from spectrum (below and above negative eigenvalues, inside gap λ < c)
        # Note k ≈ 0.108–0.127 for KdV7, so L = 90 gives sech^4(k L) < 1e-15.
        for λ in (-0.5, -0.05, 0.05)
            re = maslov_evans_exterior(sys, λ; L = 90.0, steps = 1200)
            rq = maslov_evans_qr(sys, λ; L = 90.0, steps = 1200, integrator = :rk4)
            rm = maslov_evans_qr(sys, λ; L = 90.0, steps = 1200, integrator = :midpoint)
            rs = maslov_evans_qr(sys, λ; L = 90.0, steps = 1200, integrator = :stiefel_rkmk4)
            rc = evans_continuous_orth(sys, complex(λ); L = 90.0, steps = 1200)
            @test re.maslov_index == rq.maslov_index == rm.maslov_index == rs.maslov_index
            @test re.parity_ok && rq.parity_ok && rm.parity_ok && rs.parity_ok
            @test abs(re.evans_value - rq.evans_value) < 5e-6
            @test abs(re.evans_value - rs.evans_value) < 1e-5
            @test abs(re.evans_value - rm.evans_value) < 5e-4
            @test abs(re.evans_value - real(rc.value)) < 1e-5
            @test abs(imag(rc.value)) < 1e-10
            @test rm.lagrangian_defect < 1e-12
        end
        # Straddle translational zero λ = 0 on resolved spatial domain L = 90
        r0 = maslov_index(sys, 0.0; L = 90.0, steps = 1200)
        @test r0.straddled && r0.maslov_index == 1.5
    end
    loc = kdv7_discriminant_locus(1/3)
    @test loc.D_plus ≈ 1/3 && loc.D_minus ≈ 1/3
end

@testset "6D LW-SW monotone additivity vs non-monotone counterexample" begin
    # Monotone case: c = 1, ν = 0.2 -> 6D decomposes as 4D (u, w) + 2D (v)
    sys6 = lwsw_system(1.0, 0.2; dim = 6, monotone = true)
    sys4 = lwsw_system(1.0, 0.2; dim = 4, monotone = true)
    sys2_v = HamiltonianSpatialSystem(1, (x, λ) -> [λ - 0.4 + 0.8 * sech(sqrt(0.2) * x)^2 0.0; 0.0 0.5];
                                      C_minus = λ -> [λ - 0.4 0.0; 0.0 0.5],
                                      dC_dlambda = (x, λ) -> [1.0 0.0; 0.0 0.0])
    @test check_monotonicity(sys6, range(-5.0, 5.0; length = 11), 0.0).status === :positive_semidefinite
    for λ in (-1.0, -0.2, 0.15)
        r6_ext = maslov_evans_exterior(sys6, λ; L = 25.0, steps = 600)
        r6_qr  = maslov_evans_qr(sys6, λ; L = 25.0, steps = 600, integrator = :midpoint)
        r4     = maslov_evans_exterior(sys4, λ; L = 25.0, steps = 600)
        r2     = maslov_evans_exterior(sys2_v, λ; L = 25.0, steps = 600)
        @test r6_ext.maslov_index == r6_qr.maslov_index == r4.maslov_index + r2.maslov_index
        @test abs(r6_ext.evans_value - r6_qr.evans_value) < 1e-4
        @test abs(r6_ext.evans_value - r4.evans_value * r2.evans_value) < 1e-4
    end

    # Non-monotone counterexample (Chardard 2009a Section 4.2): c = 1, ν = 0.21
    sys_nm = lwsw_system(1.0, 0.21; dim = 4, monotone = false)
    v_nm = check_monotonicity(sys_nm, range(-5.0, 5.0; length = 11), 0.0)
    @test v_nm.status === :indefinite && !v_nm.exact_count_valid
    cnt = count_eigenvalues_maslov(sys_nm, -0.8, 0.35; L = 25.0, steps = 600)
    @test !cnt.exact
    # Sweep demonstrates non-monotonic staircase reversal across zeros
    grid = collect(range(-0.9, 0.35; length = 26))
    sw = maslov_sweep(sys_nm, grid; L = 25.0, steps = 500, straddle = false)
    indices = [r.maslov_index for r in sw]
    diffs = diff(indices)
    @test any(>(0), diffs) && any(<(0), diffs)
end

@testset "Coupled RD: Lazutkin-Treschev, Maslov parity, bifurcations, and 12D additivity" begin
    # Exact tangent of u_i = sech^2(x), u_i' = -2 sech^2(x) tanh(x)
    function rd_tangent(n)
        return function (x)
            s2 = sech(x)^2
            th = tanh(x)
            u_x = -2 * s2 * th
            u_xx = -2 * s2 * (1 - 3 * th^2)
            return vcat(fill(u_x, n), fill(u_xx, n))
        end
    end

    # 2-coupled RD across p = -1.0, 1.0, 3.0 (bifurcations at p = -3/2, 0, 5/2)
    t2 = rd_tangent(2)
    ps = [-1.0, -0.4, 0.5, 1.5, 3.0]
    Ts = Float64[]
    Ms = Float64[]
    for p in ps
        sys = coupled_rd_system([p])
        res = verify_maslov_parity(sys, t2; L = 12.0, steps = 300)
        ex = coupled_rd_transversality_exact([p]; normalization = :unit)
        @test res.is_transverse
        @test res.parity_consistent
        @test abs(res.invariant_T - ex) / max(abs(ex), 1e-12) < 1e-5
        @test res.x_invariance_defect < 1e-6
        push!(Ts, res.invariant_T)
        push!(Ms, res.maslov_at_zero)
    end
    events = detect_homoclinic_bifurcation(ps, Ts, Ms; symmetric = true)
    @test length(events) == 2
    @test events[1].param_bracket == (-0.4, 0.5) && events[1].kind === :pitchfork
    @test events[2].param_bracket == (1.5, 3.0) && events[2].kind === :pitchfork

    # 3-coupled RD exact check
    t3 = rd_tangent(3)
    c3 = [0.6, 1.1, 0.4]
    res3 = verify_maslov_parity(coupled_rd_system(c3), t3; L = 12.0, steps = 300)
    ex3 = coupled_rd_transversality_exact(c3; normalization = :unit)
    @test res3.parity_consistent
    @test abs(res3.invariant_T - ex3) / abs(ex3) < 1e-5

    # 12D (6-coupled ring) ortho-symplectic QR exact Morse count
    c6 = [0.3, 0.5, 0.7, 0.9, 1.1, 1.3]
    sys12 = coupled_rd_system(c6)
    eigs12 = coupled_rd_eigenvalues(c6)
    n_pos = count(>(1e-9), eigs12)
    r12 = maslov_index(sys12, 0.0; L = 10.0, steps = 300)
    @test r12.method === :qr
    @test r12.maslov_index == n_pos + 0.5
    @test r12.lagrangian_defect < 1e-11
end

@testset "Kawahara unimodal and multi-pulse Maslov combinatorics + spectral Evans" begin
    # Unimodal wave at P = -1.5: Morse index = 1 -> I_hom(0) = 1.5 (L = 28 resolves oscillatory tail)
    sys_uni = kawahara_hamiltonian_system(-1.5; L = 35.0, N = 512)
    r_uni = maslov_index(sys_uni, 0.0; L = 28.0, steps = 700)
    @test r_uni.straddled && r_uni.maslov_index == 1.5

    # Multi-pulse waves: 2(1) -> Morse 3 (I=3.5), 2(2) -> Morse 2 (I=2.5), 3(1,2) -> Morse 4 (I=4.5)
    for codes in ([1], [2], [1, 2])
        prof = kawahara_multipulse_profile(-1.5, codes; L = 45.0, N = 1024)
        sys_mp = kawahara_hamiltonian_system(-1.5; profile = prof)
        pred = multipulse_maslov_formula(codes)
        r_mp = maslov_index(sys_mp, 0.0; L = 35.0, steps = 900)
        @test r_mp.maslov_index == pred.maslov_at_zero
    end

    # 5D spectral Evans engine on 2(2) (which has a real unstable eigenvalue predicted by n_even = 1)
    prof22 = kawahara_multipulse_profile(-1.5, [2]; L = 45.0, N = 1024)
    spec22 = kawahara_spectral_system(-1.5; profile = prof22)
    ec = evans_compound(spec22, 0.3 + 0.0im; L = 28.0, steps = 500)
    eo = evans_continuous_orth(spec22, 0.3 + 0.0im; L = 28.0, steps = 500)
    @test abs(ec.value - eo.value) / max(abs(eo.value), 1e-12) < 1e-3

    # High-precision Double64 Kawahara profile residual and Evans check
    prof_d64 = kawahara_solitary_profile(Double64(-1.5); c = Double64(1), L = Double64(30), N = 512)
    @test prof_d64.residual < Double64(1e-25)
    sys_d64 = kawahara_hamiltonian_system(Double64(-1.5); c = Double64(1), profile = prof_d64)
    r_d64 = maslov_evans_exterior(sys_d64, Double64(-0.5); L = Double64(22), steps = 500)
    @test r_d64 isa MaslovResult{Double64}
    @test r_d64.maslov_index == 1 && r_d64.parity_ok
end

@testset "Good Boussinesq & Viscous Burgers cross-engine and multi-precision" begin
    # Good Boussinesq s = 0.4 (unstable, λ ≈ 0.15543) vs s = 0.6 (stable)
    gb_u = good_boussinesq_system(0.4)
    gb_s = good_boussinesq_system(0.6)
    C_circ = circle_contour(0.16, 0.05; n_points = 32)
    wu = evans_contour(gb_u, C_circ; L = 10.0, steps = 256)
    ws = evans_contour(gb_s, C_circ; L = 10.0, steps = 256)
    @test wu.reliable && wu.winding_number == 1
    @test ws.reliable && ws.winding_number == 0

    root_u8 = only(evans_zeros(gb_u, 0.155; method = :secant, L = 8.0, steps = 512))
    @test root_u8.converged && abs(real(root_u8.root) - 0.1554314) < 1e-5 && abs(imag(root_u8.root)) < 1e-7
    root_u16 = only(evans_zeros(gb_u, 0.155; method = :secant, L = 16.0, steps = 512))
    @test root_u16.converged && abs(real(root_u16.root) - 0.1558845) < 1e-5 && abs(imag(root_u16.root)) < 1e-7

    # Cross-check all four continuous-orth variants against compound matrix at λ = 0.25 + 0.1im
    z0 = 0.25 + 0.1im
    e_cmp = evans_compound(gb_u, z0; L = 10.0, steps = 300)
    for var in (:drury, :davey, :bridges_reich, :polar)
        e_co = evans_continuous_orth(gb_u, z0; L = 10.0, steps = 300, variant = var)
        @test abs(e_co.value - e_cmp.value) / abs(e_cmp.value) < 1e-5
    end

    # Viscous Burgers shock in Float64 and Double64
    for T in (Float64, Double64)
        bsys = viscous_burgers_shock_system(T(1), T(-1); nu = T(1))
        # Integrated Burgers has no zeros in Re λ >= 0
        C_b = circle_contour(Complex{T}(T(0.5), T(0.0)), T(0.25); n_points = 20)
        wb = evans_contour(bsys, C_b; L = T(12), steps = 200)
        @test wb.reliable && wb.winding_number == 0
    end
end

@testset "Forced-KdV Table 1, Krein index, edge bifurcation, periodic limit, and fronts" begin
    # Forced-KdV Table 1 (Chardard et al. 2011, F = 1.2, β = -0.3)
    fkdv = forced_kdv_critical_lengths(1.2, -0.3, 10; tol = 1e-9, steps = 1000)
    # Verify L_1, L_2, and L_10 against Chardard et al. (2011) Table 1
    @test abs(fkdv.critical_lengths[1] - 2.36823) < 2e-5
    @test abs(fkdv.critical_lengths[2] - 3.65133) < 2e-5
    @test abs(fkdv.critical_lengths[10] - 15.0646) < 2e-4
    # Cross-check with full Hamiltonian Maslov index at λ = 0 inside windows (L1, L2) and (L2, L3)
    r_win1 = maslov_index(forced_kdv_tabletop_system(1.2, -0.3, 3.0), 0.0; L = 20.0, steps = 600)
    r_win2 = maslov_index(forced_kdv_tabletop_system(1.2, -0.3, 4.4), 0.0; L = 20.0, steps = 600)
    @test r_win1.maslov_index == 1.0 && r_win2.maslov_index == 2.0

    # Kapitula Krein index fed directly from Maslov Morse count
    # Focusing NLS soliton at ω = 1: L_+ has n(L_+) = 1, dP/dω > 0 => n(D) = 1 => K_Ham = 0 (stable)
    sys_pt2 = poschl_teller_system(2; c = 1.0)
    r_pt2 = maslov_index(sys_pt2, 0.0; L = 12.0, steps = 400)
    n_L = Int(r_pt2.maslov_index - 0.5)
    @test n_L == 1
    kv_stable = hamiltonian_krein_index(n_L, [-2.0;;])
    @test kv_stable.k_ham == 0 && kv_stable.classification === :zero_index
    kv_unstable = hamiltonian_krein_index(n_L, [2.0;;])
    @test kv_unstable.k_ham == 1 && kv_unstable.is_odd_unstable

    # Edge bifurcation on perturbed_nls_edge_system around λ_branch = 1: exact slope γ'(0) = 1/3
    edge = edge_bifurcation_analysis(e -> perturbed_nls_edge_system(1.0, e), 1.0;
                                     eps_values = [-0.04, 0.04, 0.08], L = 18.0, steps = 500)
    @test abs(real(edge.predicted_slope) - 1/3) < 1e-6
    @test edge.is_genuine_eigenvalue == [false, true, true]

    # Periodic cnoidal KdV -> solitary limit
    cn_lim = periodic_to_solitary_limit(L -> kdv_cnoidal_system(1 - exp(-L)), [4.0, 8.0, 12.0], -0.5;
                                        steps_per_period = 200)
    @test cn_lim.converged_limit == 1

    # Front Maslov / conjugate points agrees with pulse Maslov away from eigenvalues
    cp = conjugate_points(poschl_teller_system(3; c = 2.0), 0.5; L = 12.0, steps = 400)
    pm = maslov_index(poschl_teller_system(3; c = 2.0), 0.5; L = 12.0, steps = 400)
    @test cp.maslov_index == pm.maslov_index == 2.0
    @test length(cp.conjugate_points) == 2

    # Sturm-Liouville shooting on large interval recovers Pöschl-Teller bound states
    pt3 = poschl_teller_system(3; c = 2.0)
    v_dir = [0.0; 1.0;;]
    sl_prob = SturmLiouvilleProblem(1, pt3.C, -12.0, 12.0, v_dir, v_dir)
    sl_res = sturm_liouville_eigenvalues(sl_prob, -6.0, 3.8; n_scan = 25, steps = 400)
    @test length(sl_res.eigenvalues) == 3
    @test maximum(abs.(sl_res.eigenvalues .- poschl_teller_eigenvalues(3; c = 2.0))) < 1e-5
end

@testset "Quickstart example and model registry script" begin
    proj = something(Base.active_project(), @__DIR__)
    ex_out = read(`$(Base.julia_cmd()) --startup-file=no --project=$proj $(joinpath(@__DIR__, "..", "docs", "examples", "first.jl"))`, String)
    @test count("parity_ok = true", ex_out) == 4
    mod_out = read(`$(Base.julia_cmd()) --startup-file=no --project=$proj $(joinpath(@__DIR__, "..", "docs", "models.jl"))`, String)
    @test length(split(strip(mod_out), '\n')) == 9
end
