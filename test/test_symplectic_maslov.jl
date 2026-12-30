# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module TestSymplecticMaslov

using Test
using LinearAlgebra
using Random
using DoubleFloats: Double64
using MaslovEvans

# Use local equations throughout. The two bound states of this Pöschl–Teller
# well have energies −3 and 0. Reversing the pencil reverses the staircase.
function scalar_well(T; direction = 1, analytic = true, depth = 6)
    C(x,λ) = T[direction*λ - 1 + depth*sech(x)^2 0; 0 1]
    far(λ) = T[direction*λ - 1 0; 0 1]
    deriv(x,λ) = T[direction 0; 0 0]
    return HamiltonianSpatialSystem(1,C; C_minus = far, dC_dlambda = analytic ? deriv : nothing)
end

function transmission(λ)
    μ = sqrt(1-λ)
    return ((μ-1)/(μ+1))*((μ-2)/(μ+2))
end

# A symmetric ring of coupled reaction–diffusion equations as in
# Chardard, Dias and Bridges (2011), equations (7.2) and (7.3).
function ring_well(n,T; weight = one(T)/8)
    G = zeros(T,n,n)
    for i in 1:n
        j = mod1(i+1,n)
        G[i,i] += weight
        G[j,j] += weight
        G[i,j] -= weight
        G[j,i] -= weight
    end
    function matrix(v,λ)
        A = zeros(T,2n,2n)
        A[1:n,1:n] .= (12v-4-λ)*I - G
        for j in 1:n
            A[n+j,n+j] = 1
        end
        return A
    end
    return HamiltonianSpatialSystem(n,(x,λ) -> matrix(sech(x)^2,λ);
        C_minus = λ -> matrix(zero(T),λ),
        dC_dlambda = (x,λ) -> Diagonal(vcat(-ones(T,n),zeros(T,n))))
end

# The v equation is independent of u and w in the long-wave and short-wave
# linearization of Chardard, Dias and Bridges (2011), equation (6.5).
# The opposite weight in the reduced pencil follows Chardard (2009), `4.2.
function resonance(which; indefinite = false)
    ν = indefinite ? 0.21 : 0.2
    modes = which === :v ? [2,5] : which === :uw ? [1,3,4,6] : collect(1:6)
    function matrix(s,λ)
        u, w = sqrt(2ν*(1-4ν))*s, 2ν*s^2
        a = λ - 2ν + 2w
        b = (indefinite ? -λ : λ) - 1 + 6w
        A = [a 0 2u 0 0 0; 0 a 0 0 0 0; 2u 0 b 0 0 0;
             0 0 0 0.5 0 0; 0 0 0 0 0.5 0; 0 0 0 0 0 1]
        return A[modes,modes]
    end
    return HamiltonianSpatialSystem(length(modes)÷2,(x,λ) -> matrix(sech(sqrt(ν)*x),λ);
                                     C_minus = λ -> matrix(0.0,λ))
end

function rotation_box(ω)
    n = length(ω)
    far = [zeros(n,n) I; I zeros(n,n)]
    C = diagm(vcat(ω,ω))
    return HamiltonianSpatialSystem(n,(x,λ) -> C; C_minus = λ -> far)
end

function action_allocations(out,p,A,z)
    compound_action!(out,p,A,z)
    return @allocated compound_action!(out,p,A,z)
end

function test_coordinates(T)
    rng = MersenneTwister(227)
    tol = 512eps(T)
    for n in 1:3
        m = 2n
        p = compound_plan(m,n)
        A = rand(rng,T,m,m) .- T(1)/2
        W = rand(rng,T,m,n)
        S = rand(rng,T,m,n)
        Z = frame_to_wedge(W)
        @test Z isa Vector{T}
        @test p isa SparseCompoundPlan
        @test p.dim == binomial(m,n)
        @test p.dim + length(p.offdiag_src) == (1+n*n)*p.dim
        @test length(unique(zip(p.offdiag_src,p.offdiag_dst))) == n*n*p.dim
        out = similar(Z)
        bytes = action_allocations(out,p,A,Z)
        if isbitstype(T)
            @test bytes == 0
        end
        # Differentiate the wedge by replacing one column at a time.
        derivative = zero(Z)
        for j in 1:n
            V = copy(W)
            V[:,j] .= A*W[:,j]
            derivative .+= frame_to_wedge(V)
        end
        @test out ≈ derivative atol=tol
        @test out ≈ compound_matrix(A,n;plan=p)*Z atol=tol
        @test wedge_pairing(frame_to_wedge(S),Z,m,n) ≈ generic_det([S W]) atol=tol
        @test induced_reversor(A,n)*Z ≈ frame_to_wedge(A*W) atol=tol
        R = Diagonal(vcat(ones(T,n),-ones(T,n)))
        @test induced_reversor(R,n)^2 ≈ I
        B = -canonical_J(n,T)*(A+transpose(A))
        Ω = symplectic_two_form(n,T)
        K = compound_matrix(B,2)
        @test norm(K*Ω) <= tol
        @test norm(transpose(Ω)*K) <= tol
        @test plucker_defect(Z,n).grassmann <= tol

        # A real symmetric graph is Lagrangian. Change its column basis
        # to rule out formulas that only work for orthonormal frames.
        Y = rand(rng,T,n,n)
        V = [Matrix{T}(I,n,n); Y+transpose(Y)] * (I+triu(rand(rng,T,n,n)))
        X, Y = V[1:n,:],V[n+1:end,:]
        P = frame_to_wedge(V)
        @test plucker_defect(P,n).total <= 512tol
        c = plucker_maslov_form(n,T)
        @test c isa Vector{Complex{T}}
        @test count(!iszero,c) == 2^n
        @test dot(conj.(c),P) ≈ generic_det(X-im*Y) atol=32tol
        @test maslov_angle_unit(V) ≈ maslov_angle_unit(P,n) atol=32tol
        @test maslov_angle_unit(V) isa Complex{T}
        @test maslov_angle_unit(V) ≈ maslov_angle_unit(-3V) atol=32tol
        Q = souriau_matrix(V)
        @test Q ≈ souriau_matrix(X,Y)
        @test transpose(Q) ≈ Q atol=tol
        @test Q'*Q ≈ I atol=tol
        @test generic_det(Q) ≈ maslov_angle_unit(V) atol=tol
        @test souriau_matrix(V,V) ≈ I atol=tol
        @test souriau_matrix(V,Matrix{T}(I,m,n)) ≈ Q atol=tol
        coeff = souriau_polynomial_coeffs(P,n)
        @test coeff isa Vector{Complex{T}}
        @test length(coeff) == n+1
        @test coeff ≈ (-1)^n .* conj.(reverse(coeff)) atol=32tol
        for μ in (zero(T), one(T), -one(T), Complex{T}(2,1))
            @test evalpoly(μ,coeff) ≈ generic_det((1-μ)*X - im*(1+μ)*Y) atol=512tol
        end
        angles = souriau_subangles(V)
        @test angles isa Vector{T}
        @test issorted(angles) && all(t -> -T(π) < t <= T(π),angles)
        @test angles ≈ souriau_subangles(P,n) atol=64tol
        @test cis(sum(angles)) ≈ maslov_angle_unit(V) atol=16tol
        vertical = [zeros(T,n,n); Matrix{T}(I,n,n)]
        @test souriau_subangles(vertical) ≈ fill(T(π),n) atol=tol
        @test souriau_subangles(frame_to_wedge(vertical),n) ≈ fill(T(π),n) atol=tol
    end
end

@testset "Maslov–Evans and conjugate points" begin
    @testset "Lexical signs, sparse tables and exterior coordinates" begin
        @test wedge_basis(4,2) == [[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]]
        @test wedge_basis(0,0) == [Int[]]
        @test compound_matrix([2 3; 7 11],0) == [0;;]
        @test compound_matrix([2 3; 7 11],2) == [13;;]
        @test compound_matrix([2 3; 7 11],1) == [2 3; 7 11]
        @test symplectic_two_form(2) == [0,1,0,0,1,0]
        @test plucker_maslov_form(2) == [1,0,-im,im,0,-1]
        # The eight signed minors in the preprint, equation (4.4).
        expected = Dict([1,2,3]=>1,[1,5,6]=>-1,[2,4,6]=>1,[3,4,5]=>-1,
                        [1,2,6]=>-im,[1,3,5]=>im,[2,3,4]=>-im,[4,5,6]=>im)
        @test plucker_maslov_form(3) == [get(expected,a,0) for a in wedge_basis(6,3)]
        @test plucker_defect([1,0,0,0,0,1],2) == (; grassmann=2,lagrangian=0,total=2)
        @test plucker_defect([0,1,0,0,0,0],2).lagrangian == 1
        for n in (3,4)
            z = zeros(binomial(2n,n))
            z[1] = z[end] = 1
            @test plucker_defect(z,n).grassmann == 1
            @test plucker_defect(z,n).lagrangian == 0
            z .= 0
            z[findfirst(==(vcat(1:n-1,n+1)), wedge_basis(2n,n))] = 1
            @test plucker_defect(z,n).lagrangian == 1
        end
        X = ComplexF64[1 2 3; im -1 0; 4 5im 7]
        @test wedge_product(X[:,1],X[:,2]) == frame_to_wedge(X[:,1:2])
        for k in 0:3
            @test wedge_pairing(frame_to_wedge(X[:,1:3-k]),frame_to_wedge(X[:,4-k:3]),3,k) ≈ det(X)
        end
        for T in (Float32,Float64,Double64,BigFloat)
            @testset "Coordinates in $T" begin
                test_coordinates(T)
            end
        end
        @test_throws ArgumentError wedge_basis(3,4)
        @test_throws DimensionMismatch compound_matrix(zeros(2,3),1)
        @test_throws DimensionMismatch compound_matrix(zeros(2,2),1;plan=compound_plan(2,2))
        z = zeros(2)
        @test_throws ArgumentError compound_action!(z,compound_plan(2,1),zeros(2,2),z)
        @test_throws DimensionMismatch frame_to_wedge(zeros(1,2))
        @test_throws DimensionMismatch wedge_pairing(z,z,4,2)
        @test_throws DimensionMismatch plucker_defect(ones(2),2)
        @test_throws DomainError maslov_angle_unit(zeros(2),1)
        @test_throws DimensionMismatch souriau_matrix(ones(3,2))
    end

    @testset "The scalar staircase and the Evans sign in $T" for T in (Float32,Float64,Double64,BigFloat)
        s = scalar_well(T)
        λ = -one(T)
        for (method,scheme) in ((:exterior,:rk4),(:qr,:midpoint),(:qr,:rk4),(:qr,:stiefel_rkmk4))
            r = maslov_index(s,λ;method,integrator=scheme,L=9,steps=360,store_path=true,check_mono=true)
            @test r isa MaslovResult{T}
            @test r.method === method
            @test r.maslov_index == 1
            @test r.parity_ok && !r.straddled
            @test r.evans_value isa T
            @test abs(r.evans_value-transmission(λ)) < (scheme === :midpoint ? T(1)/2000 : T(1)/100000)
            @test r.monotonicity.status === :positive_semidefinite
            @test r.monotonicity.exact_count_valid
            @test r.x_grid[1] == -9 && r.x_grid[end] == 9
            @test length(r.x_grid) == length(r.angles_path)
            @test maximum(abs,diff(r.angles_path)) < T(π)/2
            @test abs(last(r.angles_path)-first(r.angles_path)-2T(π)) < T(1)/1000
            @test r.lagrangian_defect <= 32eps(T)
            @test r.orthogonality_defect <= 2048eps(T)
        end
        eig = maslov_index(s,zero(T);L=9,steps=360)
        @test eig.straddled && eig.parity_ok
        @test eig.eigenvalue_multiplicity == 1
        @test eig.maslov_index == 3//2
        @test abs(eig.evans_value) < T(1)/10000
        @test isempty(eig.x_grid) && isempty(eig.angles_path)
        @test isnothing(eig.monotonicity)
        fd = check_monotonicity(scalar_well(T;analytic=false),T[-1,0,1],λ)
        @test fd.status === :positive_semidefinite
        @test fd.max_eigenvalue ≈ one(T) rtol=sqrt(eps(T))*4
        @test fd.min_eigenvalue == zero(T)
        crossing = conjugate_points(s,T(1)/2; L=10,steps=401)
        @test crossing isa FrontMaslovResult{T}
        @test crossing.maslov_index == length(crossing.conjugate_points) == 2
        @test all(c -> c.sign == 1 && c.quadratic_slope > 0, crossing.conjugate_points)
        @test size(crossing.subangle_paths) == (1,length(crossing.x_grid))
        @test vec(sum(crossing.subangle_paths;dims=1)) == crossing.total_angle_path
        @test crossing.evans_value ≈ maslov_evans_qr(s,T(1)/2;L=10,steps=401).evans_value atol=512eps(T)
    end

    @testset "Parameter orientation, straddling and counting" begin
        s = scalar_well(Float64)
        grid = [-4.0,-3,-1,0,0.5]
        results = maslov_sweep(s,grid;L=12,steps=480)
        @test getproperty.(results,:maslov_index) == [0,0.5,1,1.5,2]
        @test getproperty.(results,:straddled) == [false,true,false,true,false]
        @test all(r -> r.parity_ok, results)
        reverse_s = scalar_well(Float64;direction=-1)
        opposite = maslov_sweep(reverse_s,-grid;L=12,steps=480,check_mono=true)
        @test getproperty.(opposite,:maslov_index) == getproperty.(results,:maslov_index)
        @test all(r -> r.monotonicity.status === :negative_semidefinite, opposite)
        @test !maslov_index(s,0.0;straddle=false).straddled
        @test maslov_index(s,0.0;method=:qr,expected_multiplicity=1).maslov_index == 1.5
        @test maslov_index(s,0.0;eps_init=2,expected_multiplicity=1).straddled
        @test_throws MaslovEvansError maslov_index(s,0.;expected_multiplicity=2,max_straddle=3)
        # A double eigenvalue yields an integer average with no parity reversal.
        double = ring_well(2,Float64;weight=0)
        m = maslov_index(double,0.0;L=12,steps=480,expected_multiplicity=2)
        @test m.straddled && m.eigenvalue_multiplicity == 2
        @test m.maslov_index == 3
        for (sys,a,b) in ((s,-4.,0.5),(reverse_s,-0.5,4.))
            c = count_eigenvalues_maslov(sys,a,b;L=12,steps=480)
            @test c.exact && c.count == c.lower_bound == 2
            @test abs(c.maslov_b-c.maslov_a) == 2
        end
        for (sys,a,b) in ((s,-4.,0.), (reverse_s,0.,4.))
            c = count_eigenvalues_maslov(sys,a,b;L=12,steps=480)
            @test !c.exact && c.monotonicity.exact_count_valid
            @test abs(c.maslov_b-c.maslov_a) == 1.5
            @test c.count == c.lower_bound == 2
        end
        free = scalar_well(Float64;depth=0)
        @test maslov_evans_exterior(free,-2.0).evans_value ≈ 1
        for scheme in (:midpoint,:rk4,:dp54)
            @test maslov_evans_qr(free,-24.0;integrator=scheme).evans_value ≈ 1 atol=5e-12
        end
        for offset in (-1e-5,-1e-6,1e-6,1e-5)
            near = maslov_index(s,offset)
            @test !near.straddled && near.parity_ok
            @test near.maslov_index == (offset > 0 ? 2 : 1)
        end
        @test maslov_evans_exterior(s,-1.0;integrator=:midpoint).parity_ok
        coarse = maslov_evans_exterior(s,0.5;L=10,steps=4,store_path=true)
        @test maximum(abs,diff(coarse.angles_path)) < π/2
        @test length(coarse.x_grid) > 5
        @test coarse.maslov_index == 2
        errors = [abs(maslov_evans_exterior(s,-1.;L=12,steps=N).evans_value-transmission(-1.))
                  for N in (240,480,960)]
        @test all(>(10),errors[1:2]./errors[2:3])
        zero_s = HamiltonianSpatialSystem(1,(x,λ) -> [-1 0;0 1])
        @test check_monotonicity(zero_s,[0],0.).status === :zero
        bad = HamiltonianSpatialSystem(1,s.C;dC_dlambda=(x,λ) -> [1 1;0 0])
        @test !check_monotonicity(bad,[0],0.).exact_count_valid
        twisted = HamiltonianSpatialSystem(1,(x,λ) -> [λ^3-λ-3 0;0 1];
                                           dC_dlambda=(x,λ) -> [3λ^2-1 0;0 0])
        @test !count_eigenvalues_maslov(twisted,-1.,1.;L=3,steps=60).exact
        @test_throws ArgumentError check_monotonicity(s,[],0.)
        @test_throws ArgumentError check_monotonicity(zero_s,[0],0.;fd_step=0)
        @test_throws ArgumentError maslov_index(s,0.;method=:unknown)
        @test_throws ArgumentError maslov_evans_qr(s,-1.;integrator=:unknown)
        @test_throws ArgumentError maslov_index(s,0.;steps=0)
        @test_throws ArgumentError maslov_index(s,0.;L=-1)
        @test_throws ArgumentError count_eigenvalues_maslov(s,0.,-1.)
        @test_throws MaslovEvansError maslov_evans_exterior(s,2.)
    end

    @testset "Sign changes across samples with unequal scales" begin
        # A large sample on the left must not set the tolerance on the right.
        weight(x) = 1e16*max(0.0,1-(x+1)^2)^2 - 1
        sys = HamiltonianSpatialSystem(1,(x,λ) -> [λ*weight(x)-1 0;0 1];
            dC_dlambda = (x,λ) -> Diagonal([weight(x),0.0]))
        for xs in ([-1,1], [1,-1])
            v = check_monotonicity(sys,xs,0.0)
            @test (v.min_eigenvalue,v.max_eigenvalue) == (-1.0,1e16)
            @test v.status === :indefinite && !v.exact_count_valid
        end
        @test check_monotonicity(sys,[1],0.0).status === :negative_semidefinite
        @test check_monotonicity(sys,[-1],0.0).status === :positive_semidefinite
        spatial = count_eigenvalues_maslov(sys,-1e-16,0.;L=2,steps=32)
        @test spatial.monotonicity.status === :indefinite && !spatial.exact
        # The two signs can also occur at distinct values of the parameter.
        # The arctangent keeps the far field hyperbolic despite its steep slope.
        scale = 1e16
        narrow = HamiltonianSpatialSystem(1,
            (x,λ) -> [-2 + atan(scale*λ) - λ 0;0 1];
            dC_dlambda = (x,λ) -> [scale/(1+(scale*λ)^2)-1 0;0 0])
        c = count_eigenvalues_maslov(narrow,0.,1.;L=2,steps=32)
        @test c.monotonicity.status === :indefinite
        @test !c.exact && !c.monotonicity.exact_count_valid
    end

    @testset "Coupled reaction–diffusion and the dimension transition" begin
        for n in (2,3,4,6)
            s = ring_well(n,Float64)
            a = maslov_index(s,1.;L=10,steps=400,check_mono=true)
            @test a.method == (n <= 3 ? :exterior : :qr)
            @test a.maslov_index == n && a.parity_ok
            @test a.monotonicity.status === :negative_semidefinite
            b = maslov_evans_qr(s,1.;L=10,steps=400,integrator=:rk4)
            @test b.maslov_index == n && b.parity_ok
            @test b.orthogonality_defect < 1e-12
            @test b.lagrangian_defect < 1e-9
            @test maslov_index(s,0.;L=12,steps=480).maslov_index == n+1//2
            c = conjugate_points(s,1.;L=10,steps=400)
            @test c.maslov_index == length(c.conjugate_points) == n
            @test all(p -> p.sign == 1, c.conjugate_points)
            @test size(c.subangle_paths,1) == n
        end
        s = ring_well(2,Float64)
        q = maslov_evans_qr(s,1.;L=8,steps=400,integrator=:stiefel_rkmk4)
        @test q.parity_ok && q.maslov_index == 2
        @test q.lagrangian_defect < 1e-12
        @test q.evans_value ≈ maslov_evans_qr(s,1.;L=8,steps=400,integrator=:rk4).evans_value rtol=1e-4
    end

    @testset "Decoupling and an indefinite resonance pencil" begin
        full, uw, v = resonance.((:full,:uw,:v))
        for λ in (-1.5,-0.2,0.1)
            run(s) = maslov_evans_exterior(s,λ;L=20,steps=800)
            a, b, c = run(full), run(uw), run(v)
            @test a.maslov_index == b.maslov_index + c.maslov_index
            @test a.evans_value ≈ b.evans_value*c.evans_value rtol=0.001
            @test a.maslov_index == maslov_evans_qr(full,λ;L=20,steps=800).maslov_index
            @test a.parity_ok && b.parity_ok && c.parity_ok
        end
        mixed = resonance(:uw;indefinite=true)
        v = check_monotonicity(mixed,[-2,0,2],0.)
        @test v.status === :indefinite && !v.exact_count_valid
        @test v.min_eigenvalue ≈ -1 && v.max_eigenvalue ≈ 1
        c = count_eigenvalues_maslov(mixed,-0.3,0.1;L=20,steps=600)
        @test !c.exact && c.monotonicity.status === :indefinite
        @test c.lower_bound == abs(c.maslov_b-c.maslov_a)
        reversal = maslov_sweep(mixed,[-0.1,0.1,0.3]; L=30, steps=1200)
        @test getproperty.(reversal,:maslov_index) == [2,1,2]
    end

    @testset "Periodic unstable planes, neutral modes and long waves" begin
        for T in (Float32,Float64,Double64,BigFloat)
            s = HamiltonianSpatialSystem(1,(x,λ) -> T[-1 0;0 1];period=T(2))
            r = periodic_maslov_index(s,zero(T);steps_per_period=48,store_path=true)
            @test r isa PeriodicMaslovResult{T}
            @test r.converged && r.hyperbolic
            @test r.growth_multiplier ≈ exp(T(2)) rtol=T(1)/100000
            @test r.collinearity_residual <= max(T(1)/10^8,8eps(T))
            @test r.maslov_index == 0
            @test r.x_grid[1] == 0 && r.x_grid[end] == 2
            @test length(r.x_grid) == length(r.angles_path)
        end
        # At the first parametric resonance the unstable line changes
        # orientation in one period, giving a negative real multiplier.
        hill = HamiltonianSpatialSystem(1,(x,λ) -> [λ+0.8cos(2x) 0;0 1];period=π)
        h = periodic_maslov_index(hill,1.;steps_per_period=120)
        q = periodic_maslov_index(hill,1.;steps_per_period=120,method=:qr)
        @test h.hyperbolic && q.hyperbolic
        @test h.maslov_index == q.maslov_index == 1
        @test h.growth_multiplier < -1
        @test h.growth_multiplier ≈ q.growth_multiplier
        @test periodic_maslov_index(hill,1.;steps_per_period=120).iterations == h.iterations
        @test !periodic_maslov_index(hill,1.;max_periods=1).converged
        neutral = HamiltonianSpatialSystem(1,(x,λ) -> [1 0;0 1];period=2π)
        @test !periodic_maslov_index(neutral,0.;max_periods=6).hyperbolic
        identity_map = HamiltonianSpatialSystem(1,(x,λ) -> zeros(2,2);period=1)
        @test !periodic_maslov_index(identity_map,0.;max_periods=3).converged
        jordan = HamiltonianSpatialSystem(2,(x,λ) -> Diagonal([0.,-1.,1.,1.]);period=2)
        for method in (:exterior,:qr)
            stalled = periodic_maslov_index(jordan,0.;method,steps_per_period=64,max_periods=12)
            @test !stalled.hyperbolic && !stalled.converged
            r = periodic_maslov_index(jordan,0.;method,steps_per_period=64,
                                      seed_tangent=[1,0,0,0],max_periods=12)
            @test r.converged && !r.hyperbolic
            @test r.maslov_index == 0
            @test r.growth_multiplier ≈ exp(2) rtol=1e-6
        end
        high = HamiltonianSpatialSystem(4,(x,λ) -> Diagonal(vcat(-ones(4),ones(4)));period=2)
        h8 = periodic_maslov_index(high,0.;steps_per_period=64)
        @test h8.hyperbolic && h8.maslov_index == 0
        @test h8.growth_multiplier ≈ exp(8) rtol=1e-6
        family(L) = HamiltonianSpatialSystem(1,(x,λ) -> [-1 0;0 1];period=L)
        curve = periodic_to_solitary_limit(family,[2.,4.,8.],0.;steps_per_period=80)
        @test curve.maslov_indices == [0,0,0]
        @test curve.converged_limit == 0
        @test curve.wavenumbers ≈ 2π ./ curve.periods
        @test isnothing(periodic_to_solitary_limit(family,[2],0.).converged_limit)
        @test_throws ArgumentError periodic_maslov_index(scalar_well(Float64),0.)
        @test_throws ArgumentError periodic_maslov_index(hill,1.;seed_tangent=[1.,0.])
        @test_throws ArgumentError periodic_maslov_index(jordan,0.;seed_tangent=zeros(4))
        @test_throws ArgumentError periodic_to_solitary_limit(family,[2,1],0.)
    end

    @testset "Signed intersections and open paths" begin
        # Separated rotations cross the vertical plane at π/2 from the
        # left edge. Opposite directions test the entire crossing form.
        for ω in ([1.],[-1.],[1.,1.],[1.,-1.],[1.,-1.,1.])
            s = rotation_box(ω)
            r = conjugate_points(s,0.;L=2,steps=95)
            pts = r.conjugate_points
            @test length(pts) == length(ω)
            @test r.maslov_index == sum(ω)
            @test all(p -> p.multiplicity == length(ω),pts)
            @test sort(getproperty.(pts,:subangle_index)) == collect(eachindex(ω))
            @test sort(getproperty.(pts,:quadratic_slope)) ≈ sort(2ω)
            @test all(p -> abs(p.x+2-π/2) < 3e-4,pts)
            @test all(p -> p.sign == sign(p.quadratic_slope),pts)
            @test maximum(abs,diff(r.subangle_paths;dims=2)) < π/2
            open = front_maslov_index(s,0.;L=2,steps=95,reference=:horizontal)
            @test open.maslov_index == 3sum(ω)/2
        end
        # Pick the constant angular speed so that 32 midpoint steps
        # place the last column exactly on the vertical reference plane.
        endpoint = rotation_box([32tan(π/128)])
        last = conjugate_points(endpoint,0.;L=1,steps=32,reference=[0.;1.;;])
        @test last.maslov_index == 0.5
        @test only(last.conjugate_points).x == 1
        s = rotation_box([1.])
        coarse = conjugate_points(s,0.;L=2,steps=40,reference=:vertical)
        fine = conjugate_points(s,0.;L=2,steps=80,reference=:vertical)
        @test abs(only(fine.conjugate_points).x+2-π/2) <
              abs(only(coarse.conjugate_points).x+2-π/2)/3
        @test_throws ArgumentError conjugate_points(s,0.;reference=:unknown)
        @test_throws ArgumentError conjugate_points(s,0.;reference=zeros(2,1))

        # A smooth tanh step gives different stable and unstable far fields.
        front = HamiltonianSpatialSystem(1,(x,λ) -> [6sech(x)^2-1+λ-tanh(x)/4 0;0 1];
            C_minus = λ -> [λ-0.75 0;0 1], C_plus = λ -> [λ-1.25 0;0 1])
        @test_throws ArgumentError maslov_index(front,0.5)
        a = front_maslov_index(front,0.5;L=12,steps=600)
        b = conjugate_points(front,0.5;L=12,steps=600,integrator=:rk4)
        @test a.maslov_index == b.maslov_index == 2
        @test length(a.conjugate_points) == 2
        @test getproperty.(a.conjugate_points,:x) ≈ getproperty.(b.conjugate_points,:x) atol=0.003
        @test a.evans_value ≈ b.evans_value rtol=0.005
        @test all(p -> p.sign == 1, a.conjugate_points)
        @test maximum(abs,diff(a.total_angle_path)) < π/2
        @test conjugate_points(front,-1.;L=12,steps=600).maslov_index == 1
    end
end

end
