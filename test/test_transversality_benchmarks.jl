# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using MaslovEvans
using DoubleFloats: Double64
using LinearAlgebra: Diagonal, I, det, eigvals, issymmetric, norm

# The polynomial basis y^j with y = sech²(kx) is invariant under two
# derivatives up to a degree increase of one. Check the two KdV7 waves
# without using a numerical difference of order six.
function _test_kdv7_identity(mixed)
    A = mixed ? big(1039500)//2159^2 : big(519750)//769^2
    c = mixed ? big(710000)//2159^2 : big(180000)//769^2
    σ = mixed ? big(2159)//10000 : big(769)//2500
    k2 = mixed ? big(25)//2159 : big(25)//1538
    function second(u)
        result = zero(u)
        for j in 1:5
            result[j] += 4j^2*k2*u[j]
            result[j+1] -= 2j*(2j+1)*k2*u[j]
        end
        return result
    end
    u = A .* [0,Int(mixed),1,0,0,0]
    sq = zero(u)
    for i in 1:3, j in 1:3
        sq[i+j] += u[i]*u[j]
    end
    v = second(u)
    w = second(v)
    return iszero(σ*second(w)-w+v+sq/2-c*u)
end

function _test_rd_tangent(n,x)
    y = tanh(x)
    return -2sech(x)^2 .* vcat(fill(y,n),fill(1-3y^2,n))
end

_test_kw_defect(f,p,x,c = 1) = abs(f(x,4)-p*f(x,2)+c*f(x)-f(x)^2)

# A second computation of the fourth table-top transition. Shoot the
# displacement itself with no phase transformation or renormalization.
function _test_tabletop_ratio(L,n)
    h = 42/n
    u,v = 1.0,sqrt(1.2)
    a(x) = 1.2*(1+tanh(0.3*(x-L))-tanh(0.3*(x+L)))
    for j in 1:n
        x = (j-1-n)*h
        am = a(x+h/2)
        k1,l1 = v,a(x)*u
        k2,l2 = v+h*l1/2,am*(u+h*k1/2)
        k3,l3 = v+h*l2/2,am*(u+h*k2/2)
        k4,l4 = v+h*l3,a(x+h)*(u+h*k3)
        u += h*(k1+2k2+2k3+k4)/6
        v += h*(l1+2l2+2l3+l4)/6
    end
    return u/v
end

@testset "Transversality, Krein index, spectral edges and canonical benchmarks" begin
    @testset "Scalar and graph spectra" begin
        @test poschl_teller_eigenvalues() == [-3,0]
        @test poschl_teller_eigenvalues(3; c = 2) == [-5,0,3]
        @test iszero(poschl_teller_evans_exact(-5; m = 3,c = 2))
        @test poschl_teller_evans_exact(-12; m = 3,c = 2) ≈ 1/35
        @test poschl_teller_evans_exact(4; m = 3,c = 2) == -1
        @test abs(poschl_teller_evans_exact(5; m = 3,c = 2)) ≈ 1
        @test poschl_teller_evans_exact(3+im; m = 0) == 1
        @test_throws ArgumentError poschl_teller_system(-1)
        @test_throws ArgumentError coupled_rd_system(Float64[])
        @test coupled_rd_eigenvalues([1.0]) == [-5,-3,-2,0,3,5]
        @test coupled_rd_eigenvalues([1.0,0.0]) == coupled_rd_eigenvalues([1.0])
        @test coupled_rd_eigenvalues(ones(3)) == [-6,-6,-3,-3,-3,0,2,2,5]
        for n in 4:7
            # Independent circulant spectrum for a unit ring.
            expected = sort([v - 4sinpi(k/n)^2 for v in (-3,0,5) for k in 0:n-1])
            @test coupled_rd_eigenvalues(ones(n)) ≈ expected
        end
        w = [0.7,-0.5,1.3]
        s = coupled_rd_system(w)
        @test s.C(0,0)[1:3,1:3] ≈ [6.0 0.7 1.3; 0.7 7.8 -0.5; 1.3 -0.5 7.2]
        @test MaslovEvans.hamiltonian_B(s,0.,0.)[1:3,4:6] == I
        @test coupled_rd_eigenvalues(w) ≈ coupled_rd_eigenvalues(reverse(w))
        @test coupled_rd_transversality_exact(1) ≈ 8sqrt(6)*5*3/225
        @test coupled_rd_transversality_exact(w) ≈ coupled_rd_transversality_exact(reverse(w))
        @test coupled_rd_transversality_exact(ones(3)) ≈ (18sqrt(7)*2*(-2)/225)^2
        @test all(iszero, coupled_rd_transversality_exact.([-1.5,0,2.5]))
        @test_throws DomainError coupled_rd_transversality_exact(-2)
    end

    @testset "Canonical matrices in $T" for T in (Float32,Float64,Double64,BigFloat)
        a = T(1)
        x = a/4
        z = complex(x,a)
        systems = (poschl_teller_system(3;c = 2a),coupled_rd_system([1,2,3];T),
            lwsw_system(a,a/5),lwsw_system(a,a/5; dim = 4,monotone = false),
            kdv7_system(:sech6;T),kdv7_system(:sech6_sech4;T),nls_soliton_system(a),
            perturbed_nls_edge_system(a,x),forced_kdv_tabletop_system(a+x,-x,3a),
            kawahara_hamiltonian_system(-a;profile = y -> sech(y)^4))
        for sys in systems
            @test eltype(sys.C(x,x)) == T
            @test issymmetric(sys.C(x,z))
            @test isapprox(sys.C(x,x)-sys.C(x,-x),2x*sys.dC_dlambda(x,x);
                           atol = 16eps(T))
            @test sys.C_minus(z) == sys.C_plus(z)
            @test sys.C(x,x) == sys.C(-x,x)
        end
        @test eltype(coupled_rd_eigenvalues(ones(T,4))) == T
        @test poschl_teller_evans_exact(x; c = a) isa T
        @test poschl_teller_evans_exact(x) isa T
        @test eltype(perturbed_nls_edge_system(a).C(0,0)) == T
        @test coupled_rd_transversality_exact(a) isa T
        @test eltype(good_boussinesq_system(x).A(x,z)) == Complex{T}
        @test eltype(viscous_burgers_shock_system(a,-a; nu = a).A(x,z)) == Complex{T}
        @test burgers_shock_evans_exact(x; u_left = a, u_right = -a, nu = a) isa T
        @test burgers_shock_evans_exact(x) isa T
        @test eltype(viscous_burgers_shock_system(a,-a).A(x,z)) == Complex{T}
        periodic = kdv_cnoidal_system(x)
        @test periodic.period isa T
        @test periodic.profile(x+periodic.period) ≈ periodic.profile(x)
        @test abs(periodic.profile(periodic.period/2)) < 64eps(T)
        @test periodic.profile(0) ≈ 2x
        @test periodic.profile(periodic.period/4) ≈ 2x*sqrt(1-x)/(1+sqrt(1-x))
        @test hamiltonian_krein_index(2,T[-1 2; 2 -1]).hessian_eigenvalues ≈ T[-3,1]
    end

    @testset "Exact profiles and travelling-wave pencils" begin
        @test _test_kdv7_identity(true)
        @test _test_kdv7_identity(false)
        for (branch,σ,c,k,A) in ((:sech6_sech4,2159/10000,710000/2159^2,
                                  sqrt(25/2159),1039500/2159^2),
                                 (:sech6,769/2500,180000/769^2,sqrt(25/1538),519750/769^2))
            s = kdv7_system(branch)
            @test s.profile(2) ≈ A*(sech(2k)^6 + (branch == :sech6_sech4)*sech(2k)^4)
            @test s.C_minus(0)[1,1] ≈ -c
            μ = 0.75
            @test det(μ*I-MaslovEvans.hamiltonian_B_minus(s,0)) ≈
                  (σ*μ^6-μ^4+μ^2-c)/σ
        end
        @test_throws ArgumentError kdv7_system(:unknown)
        @test kdv7_discriminant_locus(0).D_plus == 1/4
        @test kdv7_discriminant_locus(1/4).D_minus == 0
        @test kdv7_discriminant_locus(1/3).cusp == (1/3,1/3)
        for σ in (-1.,0.1,1/3)
            d = kdv7_discriminant_locus(σ)
            for c in (d.D_plus,d.D_minus)
                @test abs(27c^2*σ^2 + (4-18σ)*c + 4σ-1) < 1e-12
            end
        end
        @test_throws DomainError kdv7_discriminant_locus(0.5)
        s4 = lwsw_system(1,0.2; dim = 4)
        s6 = lwsw_system(1,0.2)
        ids = [1,3,4,6]
        @test s4.C(0.7,0.1) == s6.C(0.7,0.1)[ids,ids]
        @test s6.profile(0).w == 0.4
        @test s6.profile(0).u^2 ≈ 0.08
        @test lwsw_system(1,0.21;dim = 4,monotone = false).dC_dlambda(0,0)[2,2] == -1
        @test lwsw_system(1,0.21;monotone = false).dC_dlambda(0,0)[3,3] == -1
        @test_throws ArgumentError lwsw_system(1,0.25)
        @test_throws ArgumentError lwsw_system(1,0.2;dim = 3)
        g = good_boussinesq_system(0.5)
        @test g.A(0,1)[4,:] ≈ [-1+9*0.75^2/6,1,-1.5,0]
        @test count(z -> real(z)>0,eigvals(g.A_minus(0.1))) == g.k_unstable == 2
        @test_throws DomainError good_boussinesq_system(1)
        b = viscous_burgers_shock_system(3.,-1.;nu = 2.)
        @test b.A_minus(1)[2,:] == [0.5,1.]
        @test b.A_plus(1)[2,:] == [0.5,-1.]
        @test b.A(1.,0.)[2,2] ≈ -tanh(0.5)
        @test burgers_shock_evans_exact(0.) == -1
        @test burgers_shock_evans_exact(1.; u_left = 3.,u_right = -1.,nu = 2.) ≈ -sqrt(3)
        @test_throws ArgumentError viscous_burgers_shock_system(-1.,1.)
        n = nls_soliton_system(2.)
        @test n.profile(0) == 2
        @test MaslovEvans.hamiltonian_B(n,0.,1.) ==
              [0 0 1 0; 0 0 0 -1; -10 1 0 0; 1 2 0 0]
        @test det(MaslovEvans.hamiltonian_B_minus(n,2im)) ≈ 0
        @test kdv_cnoidal_system(0).period ≈ π
        @test kdv_cnoidal_system().period ≈ 3.7081493546027438
        @test kdv_cnoidal_system(0.5;c = 3).C(0.1,0.) ≈ kdv_cnoidal_system().C(0.1,0.)
        @test_throws DomainError kdv_cnoidal_system(1.)
    end


    @testset "Kawahara profiles, derivatives and spatial orientation" begin
        wave = kawahara_solitary_profile(13/6)
        @test maximum(abs(wave(x)-35/24*sech(x/sqrt(24))^4) for x in -8:0.25:8) < 1e-12
        @test wave(0,2) ≈ -35/144
        @test wave(1;derivative = 1) ≈ -4tanh(1/sqrt(24))*wave(1)/sqrt(24)
        for (T,tol) in ((Float32,1e-5),(Float64,1e-12),(Double64,1e-28),(BigFloat,1e-75))
            p = T(-1.5)
            f = kawahara_solitary_profile(p)
            @test f(0) isa T
            @test f.residual < tol
            @test maximum(_test_kw_defect(f,p,x) for x in range(-f.L,f.L;length = 37)) < tol
            @test f(0) > f(2) > 0
        end
        f = kawahara_multipulse_profile(-1.5,[1])
        @test f(2) > f(0) > 0
        @test f(3) ≈ f(-3)
        @test f(2,1) ≈ -f(-2,1)
        @test maximum(_test_kw_defect(f,-1.5,x) for x in -15:0.3:15) < 1e-12
        for T in (Float64,Double64)
            p = T(-1.5)
            g = kawahara_multipulse_profile(p,[1,2])
            @test abs(g(-2)-g(2)) > 0.5
            @test minimum(g.(g.centers)) > 0.8
            @test maximum(_test_kw_defect(g,p,x) for x in range(-g.L,g.L;length = 51)) <
                  (T == Float64 ? 1e-12 : 1e-28)
            S = kawahara_spectral_system(p;profile = g)
            @test S.A(T(1),T(0))[4,1] == 2g(-1)-1
        end
        s = kawahara_hamiltonian_system(-1.5; profile = f)
        q = kawahara_spectral_system(-1.5; profile = f)
        @test s.profile === f
        μ, λ = 0.7,0.2
        @test det(μ*I-MaslovEvans.hamiltonian_B(s,0.,λ)) ≈ μ^4 + 1.5μ^2 + 1 - 2f(0) - λ
        @test det(μ*I-q.A_minus(λ)) ≈ μ^5+1.5μ^3+μ+λ
        @test count(z -> real(z)>0,eigvals(q.A_minus(λ))) == q.k_unstable == 2
        @test count(z -> real(z)<0,eigvals(q.A_plus(λ))) == q.k_stable == 3
        scaled = kawahara_solitary_profile(-3.; c = 4)
        @test _test_kw_defect(scaled,-3,1.73,4) < 1e-12
        @test_throws ArgumentError kawahara_multipulse_profile(-1.5,[0])
        @test_throws DomainError kawahara_solitary_profile(-2.)
        @test_throws DomainError kawahara_multipulse_profile(2.,[1])
        @test_throws MaslovEvansError kawahara_solitary_profile(-1.5;N = 32)
    end

    @testset "Oriented transversality and Maslov parity" begin
        t = x -> _test_rd_tangent(2,x)
        for (p,idx) in ((1.,2.5),(3.,1.5))
            sys = coupled_rd_system([p])
            r = verify_maslov_parity(sys,t)
            @test r.maslov_at_zero == idx
            @test r.parity_consistent && r.is_transverse
            @test r.invariant_T ≈ coupled_rd_transversality_exact(p;normalization = :unit) rtol = 1e-7
            @test r.x_invariance_defect < 1e-10
            @test r.norm_integral ≈ 32/15
            @test r.evans_slope_D0 ≈ -r.invariant_T*32/15
            q = lazutkin_treschev(sys,x -> 2t(x);match_x = 0.25,maslov_at_zero = idx+1)
            @test !q.parity_consistent
            @test q.evans_slope_D0 ≈ r.evans_slope_D0 rtol = 1e-7
        end
        for p in (-1.5,0.,2.5)
            r = lazutkin_treschev(coupled_rd_system([p]),t)
            @test !r.is_transverse && r.sign_T == 0
        end
        w = [0.5,1.0,2.0]
        r = lazutkin_treschev(coupled_rd_system(w),x -> _test_rd_tangent(3,x);
                               maslov_at_zero = 3.5)
        @test r.invariant_T ≈ coupled_rd_transversality_exact(w;normalization = :unit) rtol = 1e-7
        @test r.parity_consistent
        @test r.norm_integral ≈ 16/5
        @test_throws ArgumentError lazutkin_treschev(coupled_rd_system(w),t;match_x = 40)
        ev = detect_homoclinic_bifurcation([0.,1.,2.,3.],[-1.,0.,1.,-2.],
                                           [1.5,2.,2.5,1.5]; symmetric = [true,true,true,false])
        @test length(ev) == 2
        @test ev[1].param_estimate == 1 && ev[1].kind == :pitchfork
        @test ev[2].param_estimate ≈ 7/3 && ev[2].kind == :coalescence
        @test isempty(detect_homoclinic_bifurcation([1,2],[1,-1],[1.5,3.5]))
        # Rounding to machine precision would turn both tests into false positives.
        near = BigFloat(2.5) + big"1e-30"
        @test isempty(detect_homoclinic_bifurcation([1,2],[1,-1],BigFloat[1.5,near]))
        exact = detect_homoclinic_bifurcation([1,2],[1,-1],BigFloat[2.5,1.5])
        @test only(exact).delta_maslov == -1
        wave = coupled_rd_system([1.0])
        @test verify_maslov_parity(wave,t;maslov_at_zero = BigFloat(2.5)).parity_consistent
        @test !verify_maslov_parity(wave,t;maslov_at_zero = near).parity_consistent
    end

    @testset "Feasibility of Hamiltonian–Krein counts" begin
        # A real pair contributes one. Each other count contributes two.
        for bad in (hamiltonian_krein_index(0,1.;k_real = 2),
                    hamiltonian_krein_index(3,1.;k_real = 2),
                    hamiltonian_krein_index(2,1.;k_real = 1),
                    hamiltonian_krein_index(1,1.;k_complex = 1),
                    hamiltonian_krein_index(1,1.;k_complex = typemax(Int)),
                    hamiltonian_krein_index(1,1.;k_imag_negative = 1),
                    hamiltonian_krein_index(3,1.;k_complex = 1,k_imag_negative = 1),
                    hamiltonian_krein_index(3,1.;k_real = 1,k_complex = 0,k_imag_negative = 0),
                    hamiltonian_krein_index(0,-1.))
            @test bad.classification === :inconsistent
            @test bad.identity_satisfied === false
            @test !bad.is_odd_unstable && bad.k_real_lower == bad.k_real_upper == 0
        end
        singular = hamiltonian_krein_index(3,0.)
        @test singular.classification === :singular
        @test !singular.is_odd_unstable && singular.k_real_lower == singular.k_real_upper == 0
        feasible = hamiltonian_krein_index(3,1.;k_real = 1,k_complex = 1)
        @test feasible.identity_satisfied === nothing
        @test feasible.classification === :odd_unstable && feasible.is_odd_unstable
        @test (feasible.k_real_lower,feasible.k_real_upper) == (1,3)
    end

    @testset "Constraint inertia and interaction" begin
        k = hamiltonian_krein_index(6,[-2. 1.;1. 2.];k_real = 1,k_complex = 1,k_imag_negative = 1)
        @test k.n_negative_D == 1 && k.k_ham == 5
        @test k.identity_satisfied && k.is_odd_unstable
        @test k.k_real_lower == 1 && k.k_real_upper == 5
        k = hamiltonian_krein_index(1,-2.)
        @test k.k_ham == 0 && k.identity_satisfied === nothing
        @test hamiltonian_krein_index(1,0.).classification == :singular
        @test hamiltonian_krein_index(3,zeros(0,0)).k_ham == 3
        @test !hamiltonian_krein_index(1,1.; k_real = 0,k_complex = 0,k_imag_negative = 0).identity_satisfied
        @test_throws ArgumentError hamiltonian_krein_index(3,[0. 1.;2. 1.])
        @test_throws ArgumentError hamiltonian_krein_index(-1,1)
        m = multipulse_maslov_formula([3,1,1,3])
        @test m.n_pulses == 5 && m.n_odd == 4 && m.n_even == 0
        @test m.morse_index == 9 && m.maslov_at_zero == 9.5
        @test multipulse_maslov_formula([1,2]).predicted_real_unstable == 1
        @test multipulse_maslov_formula([1,2];r_symmetry = 0).predicted_real_unstable == 2
        @test multipulse_maslov_formula(Int[]).morse_index == 1
        d = gorshkov_ostrovsky_interaction(sech,-20:0.05:20,[0.,5.];pulse_codes = [1,2])
        @test d.interaction_potential[1] ≈ π/2
        @test d.interaction_curvature[1] ≈ -π/4 atol = 1e-7
        @test d.subharmonic_unstable == [false,true] && d.effective_mass == -1
        @test d.morse_index == 4 && d.n_pulses == 3
        no_codes = gorshkov_ostrovsky_interaction(sech,-20:0.1:20,[0.]; dP_dc = -1)
        @test only(no_codes.subharmonic_unstable) && isnan(no_codes.maslov_at_zero)
        xs = -8f0:0.25f0:8f0
        @test gorshkov_ostrovsky_interaction(sech,xs,Float32[0]).effective_mass isa Float32
        tiny = big"1e-90"
        high = gorshkov_ostrovsky_interaction(sech,xs,Float32[0];dP_dc = tiny)
        @test high.effective_mass isa BigFloat && high.effective_mass == -tiny
        @test eltype(high.interaction_potential) === BigFloat
        @test only(high.interaction_curvature) < 0
        @test only(gorshkov_ostrovsky_interaction(sech,xs,Float32[0];
                                                  dP_dc = -tiny).subharmonic_unstable)
        @test_throws DimensionMismatch gorshkov_ostrovsky_interaction(sech,1:10,[1,2];pulse_codes = [1])
    end


    @testset "Continuation through a simple branch point" begin
        es = [-0.1,-0.03,0.,0.03,0.1]
        roots = (sqrt.(9 .+ 4es) .- 3)./2
        family = e -> perturbed_nls_edge_system(1.,e)
        r = edge_bifurcation_analysis(family,1.;eps_values = es)
        @test r.predicted_slope ≈ 1/3 atol = 1e-8
        @test r.gamma_roots ≈ roots atol = 1e-9
        @test r.emerged_eigenvalues ≈ 1 .- roots.^2
        @test r.is_genuine_eigenvalue == [false,false,false,true,true]
        @test abs(r.evans_at_branch) < 1e-9
        @test r.dE_dgamma ≈ 2
        @test r.dE_deps ≈ -2/3
        supplied = edge_bifurcation_analysis(family,1.;branch_sign = -1,eps_values = es,
            evans_eval = (sys,z,g) -> 3g + 1-z - (sys.C(0,1)[1,1]-2))
        @test supplied.gamma_roots ≈ roots
        extra(e) = HamiltonianSpatialSystem(2,(x,z) -> Diagonal([z-1+(2+e)*sech(x)^2,z-4,1,1]))
        s = edge_bifurcation_analysis(extra,1.;branch_sign = -1,eps_values = es,steps = 260)
        @test s.gamma_roots ≈ roots atol = 1e-8
        @test s.is_genuine_eigenvalue == r.is_genuine_eigenvalue
        for T in (Float32, Float64, Double64, BigFloat)
            q = edge_bifurcation_analysis(identity,complex(zero(T),one(T)); eps_values = T.(es),
                                           evans_eval = (g,e) -> g-(1+im)*e)
            @test eltype(q.gamma_roots) == Complex{T}
            @test q.predicted_slope ≈ 1+im
            @test q.emerged_eigenvalues ≈ im .+ 2im .* T.(es).^2
            @test q.is_genuine_eigenvalue == r.is_genuine_eigenvalue
        end
        @test_throws MaslovEvansError edge_bifurcation_analysis(identity,0.;
            eps_values = es,evans_eval = (g,e) -> g^2-e)
        @test_throws MaslovEvansError edge_bifurcation_analysis(identity,0.;
            eps_values = es,evans_eval = (g,e) -> g-1)
        @test_throws ArgumentError edge_bifurcation_analysis(family,1.;
            branch_sign = 1,eps_values = es)
    end

    @testset "Table-top flow and independent zero crossing" begin
        f = forced_kdv_critical_lengths(1.2,-0.3,10; tol = 1e-10)
        tab = [2.36823,3.65133,5.04097,6.46378,7.89555,9.32896,10.7628,12.1967,13.6306,15.0646]
        @test f.n_plus == 10 && !f.odd_unstable
        @test all(i -> abs(f.critical_lengths[i]-tab[i]) < (i == 4 ? 2.7e-4 : 5e-5),1:10)
        @test f.critical_lengths[4] ≈ 6.46404321858 atol = 1e-9
        @test _test_tabletop_ratio(6.46404321,6000) < 0 < _test_tabletop_ratio(6.46404323,6000)
        @test abs(_test_tabletop_ratio(tab[4],6000)) > 2e-4
        @test f.asymptotic_spacing ≈ π/(2sqrt(1.2))
        @test diff(f.critical_lengths)[end] ≈ f.asymptotic_spacing atol = 1e-6
        @test forced_kdv_rotation_count(1.2,-0.3,0.) == 0
        @test forced_kdv_rotation_count(1.2,-0.3,50.) == 34
        @test forced_kdv_rotation_count(1.2,-0.3,52.) == 35
        for (i,l) in enumerate(f.critical_lengths)
            @test forced_kdv_rotation_count(1.2,-0.3,l-1e-5) == i-1
            @test forced_kdv_rotation_count(1.2,-0.3,l+1e-5) == i
        end
        @test_throws ArgumentError forced_kdv_tabletop_system(1.2,0.3,3)
        @test_throws ArgumentError forced_kdv_critical_lengths(1.2,-0.3,1;L_step = 0)
    end

    @testset "Separated Sturm–Liouville problems" begin
        frame = reshape(Float32[0,1],2,1)
        C(x,z) = [z 0;0 1]
        single = SturmLiouvilleProblem(1,C,0,1,frame,frame)
        @test single.a === 0f0 && single.b === 1f0
        @test eltype(single.left_frame) === eltype(single.right_frame) === Float32
        @test sturm_liouville_evans(single,0;steps = 40).evans_value isa Float32
        @test SturmLiouvilleProblem(1,C,0,1.0,frame,frame).a isa Float64
        @test SturmLiouvilleProblem(1,C,big"0.0",1,frame,frame).b isa BigFloat
        @test SturmLiouvilleProblem(1,C,0,1,frame,Float64.(frame)).a isa Float64
        v = [0.;1.;;]
        p = SturmLiouvilleProblem(1,(x,z) -> [z 0;0 1],0,π,v,v)
        @test sturm_liouville_evans(p,0).evans_value ≈ π
        @test sturm_liouville_evans(p,2).evans_value ≈ sinpi(sqrt(2))/sqrt(2)
        @test sturm_liouville_evans(p,4.1;integrator = :rk4).maslov_index == 2
        r = sturm_liouville_eigenvalues(p,0,12;n_scan = 2)
        @test r.converged && r.eigenvalues ≈ [1,4,9]
        @test maximum(r.evans_residuals) < 1e-10
        @test sturm_liouville_eigenvalues(p,1.,9.;n_scan = 3).eigenvalues ≈ [1,4,9]
        @test sturm_liouville_eigenvalues(p,1.00001,8.99999;n_scan = 3).eigenvalues ≈ [4]
        @test sturm_liouville_eigenvalues(p,0.,9.;n_scan = 3,steps = 80).eigenvalues ≈ [1,4,9]
        pb = SturmLiouvilleProblem(1,(x,z) -> [z 0;0 1],big"0.0",BigFloat(π),v,v)
        @test sturm_liouville_eigenvalues(pb,8,9;n_scan = 1,steps = 80).eigenvalues == [9]
        V = [zeros(2,2);Matrix{Float64}(I,2,2)]
        p2 = SturmLiouvilleProblem(2,(x,z) -> Diagonal([z,z,1.,1.]),0,π,V,V)
        r2 = sturm_liouville_eigenvalues(p2,0,12;n_scan = 2)
        @test r2.eigenvalues ≈ [1,1,4,4,9,9]
        pn = SturmLiouvilleProblem(1,(x,z) -> [z 0;0 1],0,π,reverse(v;dims = 1),v)
        @test sturm_liouville_eigenvalues(pn,-1.,7.;n_scan = 3).eigenvalues ≈ [0.25,2.25,6.25]
        @test isempty(sturm_liouville_eigenvalues(p,-2.,0.;n_scan = 2).eigenvalues)
        @test_throws ArgumentError sturm_liouville_eigenvalues(p,1,0)
        @test_throws ArgumentError sturm_liouville_evans(p,0;integrator = :bad)
    end
end
