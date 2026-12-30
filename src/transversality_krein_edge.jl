# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    hamiltonian_krein_index(n_negative_L, D_matrix; k_real = nothing,
        k_complex = nothing, k_imag_negative = nothing, tol = nothing)

Compute `K = n(L) − n(D)` for the real symmetric constraint matrix or
a signed scalar constraint. Count positive real roots, first-quadrant
roots and negative signatures on the positive imaginary axis, all with
multiplicity. The last two counts each enter twice in the full index.
An odd index forces a positive real root under the hypotheses of
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Theorem 7.1.5.
A singular constraint or inconsistent inertia invalidates the conclusion.
Partial counts must fit within `K`, and a supplied real count must have
the same parity as `K`. The field `identity_satisfied` is `nothing` for
feasible incomplete counts and `false` for impossible counts. Singular
or inconsistent results carry zero bounds and no instability certificate.

```jldoctest
julia> using MaslovEvans

julia> hamiltonian_krein_index(2, -1.0).k_real_lower
1
```
"""
function hamiltonian_krein_index(n_negative_L::Integer, D_matrix;
        k_real = nothing, k_complex = nothing, k_imag_negative = nothing, tol = nothing)
    n_negative_L >= 0 || throw(ArgumentError("The Morse index must be nonnegative."))
    counts = (k_real, k_complex, k_imag_negative)
    all(k -> isnothing(k) || (k isa Integer && k >= 0), counts) ||
        throw(ArgumentError("Spectral counts must be nonnegative integers."))
    D = D_matrix isa Real ? reshape([float(D_matrix)],1,1) : float.(Matrix(D_matrix))
    T = eltype(D)
    size(D,1) == size(D,2) && T <: AbstractFloat && all(isfinite,D) ||
        throw(ArgumentError("Supply a finite square real matrix."))
    scale = maximum(abs,D; init = zero(T))
    δ = isnothing(tol) ? 64eps(T)*scale : T(tol)
    isfinite(δ) && δ >= 0 || throw(ArgumentError("The tolerance must be finite and nonnegative."))
    maximum(abs, D-transpose(D); init = zero(T)) <= δ ||
        throw(ArgumentError("The constraint matrix must be symmetric."))
    vals = isempty(D) ? T[] : sort!(real.(last(generic_schur((D + transpose(D))/2))))
    nD = count(x -> x < -δ, vals)
    K = Int(n_negative_L) - nD
    singular = any(x -> abs(x) <= δ, vals)
    # Missing counts can only increase the sum. Widen before weighting
    # so that even the largest representable counts cannot wrap around.
    nr, nc, ni = map(k -> widen(Int)(something(k,0)), counts)
    partial_sum = nr + 2nc + 2ni
    wrong_parity = !isnothing(k_real) && K >= 0 && isodd(k_real) != isodd(K)
    check = if partial_sum > K || wrong_parity
        false
    elseif any(isnothing, counts)
        nothing
    else
        partial_sum == K
    end
    valid = !singular && K >= 0 && check !== false
    odd = valid && isodd(K)
    status, msg = if singular
        (:singular, "A constraint eigenvalue lies within tolerance of zero. The theorem requires nonsingularity.")
    elseif K < 0 || check === false
        (:inconsistent, "The supplied counts are inconsistent with the Hamiltonian–Krein identity.")
    elseif odd
        (:odd_unstable, "An odd index forces at least one positive real eigenvalue.")
    elseif K == 0
        (:zero_index, "The index excludes unstable eigenvalues under the theorem's hypotheses.")
    else
        (:even, "The index alone cannot distinguish instability from negative imaginary-axis signatures.")
    end
    return KreinIndexVerdict{T}(Int(n_negative_L), nD, K, Int(odd), valid ? K : 0, odd,
        k_real, k_complex, k_imag_negative, check, vals, status, msg)
end

"""
    detect_homoclinic_bifurcation(params, T_vals, maslov_vals; symmetric = nothing)

Bracket changes of transversality sign accompanied by a unit Maslov jump.
The estimate uses a secant or an exactly sampled zero. Supply `symmetric`
as a Boolean or as flags along the branch. A continuing symmetric branch
suggests a pitchfork, otherwise the default hypothesis is coalescence.
The labels are diagnostics, since the two counts alone cannot prove the
branch geometry. See [Chardard (2009)](@cite:Chardard2009a), pages 74–76.

```jldoctest
julia> using MaslovEvans

julia> only(detect_homoclinic_bifurcation([0,2], [-1,1], [1.5,2.5])).param_estimate
1.0
```
"""
function detect_homoclinic_bifurcation(params::AbstractVector, T_vals::AbstractVector,
                                       maslov_vals::AbstractVector; symmetric = nothing)
    length(params) == length(T_vals) == length(maslov_vals) ||
        throw(DimensionMismatch("Supply one determinant and index per parameter."))
    symmetric isa AbstractVector && length(symmetric) != length(params) &&
        throw(DimensionMismatch("Supply one symmetry flag per parameter."))
    T = float(promote_type(eltype(params), eltype(T_vals)))
    events = HomoclinicBifurcationEvent{T}[]
    prev = nothing
    for j in eachindex(params)
        isfinite(params[j]) && isfinite(T_vals[j]) || throw(ArgumentError("Nonfinite branch sample."))
        iszero(T_vals[j]) && continue
        i = prev
        prev = j
        isnothing(i) && continue
        l, r = T(T_vals[i]), T(T_vals[j])
        signbit(l) != signbit(r) || continue
        jump = maslov_vals[j] - maslov_vals[i]
        abs(jump) == 1 || continue
        a, b = T(params[i]), T(params[j])
        root = j == i+1 ? a - l*(b-a)/(r-l) : T(params[(i+j)÷2])
        sym = symmetric isa AbstractVector ? all(@view symmetric[i:j]) : symmetric === true
        push!(events, HomoclinicBifurcationEvent{T}((a,b),root,jump,l,r,
            sym ? :pitchfork : :coalescence))
    end
    return events
end

"""
    multipulse_maslov_formula(separations; r_symmetry = 1)

Evaluate the empirical gap-code rule (3.5.17) of
[Chardard (2009)](@cite:Chardard2009a), pages 69–78.
The predicted Morse count is `1 + n_even + 2n_odd`. The real-root
estimate assigns the remaining odd gaps to pairs after subtracting
`r_symmetry` constraints. This prediction does not exclude oscillatory
instabilities, including the very weak pair reported for `2(1)`.

```jldoctest
julia> using MaslovEvans

julia> multipulse_maslov_formula([1,2]).maslov_at_zero
4.5
```
"""
function multipulse_maslov_formula(separations::AbstractVector{<:Integer}; r_symmetry::Integer = 1)
    all(>(0), separations) || throw(ArgumentError("Gap codes must be positive integers."))
    r_symmetry in (0,1) || throw(ArgumentError("The constraint count must be zero or one."))
    n_pulses = length(separations)+1
    n_even = count(iseven, separations)
    n_odd = length(separations)-n_even
    morse_index = 1 + n_even + 2n_odd
    return (; n_pulses, n_even, n_odd, morse_index, maslov_at_zero = morse_index + 0.5,
            predicted_real_unstable = n_even + 1 - Int(r_symmetry))
end

"""
    gorshkov_ostrovsky_interaction(profile, x_grid, separations;
        dP_dc = 1, pulse_codes = Int[])

Approximate the symmetric overlap
`U(s) = ∫ φ(z)φ(z−s)[φ(z)+φ(z−s)] dz / 2` by trapezoidal quadrature.
The mass convention is `M = −dP/dc`. Negative `M U″` indicates an
unstable relative displacement at an equilibrium of the reduced model.
The physical distances and the optional integer gap codes are distinct.
Without codes the Morse and real-root predictions are unavailable
(`−1` and a nonfinite Maslov value). Check the tail and grid errors
before interpreting small curvatures. See [Ostrovsky and Gorshkov (2000)](@cite:Christiansen2000),
Section 4.5, and [Chardard (2009)](@cite:Chardard2009a), pages 14 and 69.

```jldoctest
julia> using MaslovEvans

julia> d = gorshkov_ostrovsky_interaction(sech, -20:0.1:20, [0.0]);

julia> d.interaction_curvature[1] < 0
true
```
"""
function gorshkov_ostrovsky_interaction(profile, x_grid::AbstractVector,
        separations::AbstractVector; dP_dc::Real = 1, pulse_codes = Int[])
    length(x_grid) >= 3 || throw(ArgumentError("Supply at least three quadrature nodes."))
    T = float(promote_type(eltype(x_grid), eltype(separations), typeof(dP_dc)))
    xs, ss = T.(x_grid), T.(separations)
    all(isfinite,xs) && all(>(0),diff(xs)) || throw(ArgumentError("Use increasing finite nodes."))
    isfinite(dP_dc) && !iszero(dP_dc) && all(isfinite,ss) ||
        throw(ArgumentError("Use finite distances and a finite nonzero mass."))
    codes = collect(Int, pulse_codes)
    isempty(codes) || length(codes) == length(ss) ||
        throw(DimensionMismatch("Each distance requires a gap code."))
    vals = profile.(xs)
    function potential(s)
        area = zero(T)
        prev = zero(T)
        for j in eachindex(xs)
            u, v = vals[j], profile(xs[j]-s)
            value = u*v*(u+v)
            j > 1 && (area += (xs[j]-xs[j-1])*(prev+value))
            prev = value
        end
        return area/4
    end
    U = T[potential(s) for s in ss]
    curvature = similar(U)
    for i in eachindex(ss)
        s = ss[i]
        h = eps(T)^(one(T)/6)*max(one(T),abs(s))
        curvature[i] = (16*(potential(s+h)+potential(s-h)) - 30U[i] -
                        potential(s+2h) - potential(s-2h))/(12h^2)
    end
    mass = -T(dP_dc)
    counts = multipulse_maslov_formula(codes)
    known = length(codes) == length(ss)
    return MultiPulseDiagnosis(codes, length(ss)+1, counts.n_even, counts.n_odd,
        known ? counts.morse_index : -1, known ? counts.maslov_at_zero : NaN,
        known ? counts.predicted_real_unstable : -1, U, curvature, mass,
        Vector{Bool}(mass .* curvature .< 0))
end


function _tabletop_inputs(F, beta, L)
    T = float(promote_type(typeof(F), typeof(beta), typeof(L)))
    isfinite(F) && F > 1 && isfinite(beta) && beta < 0 && isfinite(L) && L >= 0 ||
        throw(ArgumentError("The table-top flow requires F > 1, β < 0 and L ⩾ 0."))
    return T(F), T(beta), T(L)
end

"""
    forced_kdv_tabletop_system(F, beta, L)

Return the Hessian problem in surface displacement and its derivative
for the two obstacles of [Chardard et al. (2011)](@cite:Chardard2011),
equations (2.5) and (6.1). Here `F > 1` is the Froude number, `β < 0`
sets the front width and `2L` is the separation. The canonical sign of
`J` requires `C₁₁ = 9η − 6(F−1) − 6λ` and `C₂₂ = 1`.

```jldoctest
julia> using MaslovEvans

julia> forced_kdv_tabletop_system(1.2, -0.3, 0).profile(0) == 0
true
```
"""
function forced_kdv_tabletop_system(F::Real, beta::Real, L::Real)
    f, b, l = _tabletop_inputs(F,beta,L)
    T = typeof(f)
    profile(x) = 2*(f-1)/3 * (tanh(b*(T(x)-l)) - tanh(b*(T(x)+l)))
    blocks(η, λ) = [(9η-6*(f-1)-6λ) 0; 0 one(T)]
    M = T[6 0; 0 0]
    return _bench_hamiltonian(1, blocks, profile, -M, "Forced KdV table-top"; weight = M)
end

# In y = R sin θ, y′ = q R cos θ the unstable phase starts at π/4.
# Evenness lets us match at the centre before forward growth hides the
# stable component. Crossings of successive multiples of π/2 alternate
# between Neumann and Dirichlet conditions there.
function _tabletop_phase(F, b, l, xmax, steps)
    T = typeof(F)
    q = sqrt(6*(F-1))
    h = xmax/steps
    θ = T(π)/4
    v(x) = tanh(b*(x-l)) - tanh(b*(x+l)) - 2
    slope(y,w) = q*(1+w*sin(y)^2)
    w = v(-xmax)
    for j in 1:steps
        x = (j-steps)*h
        wm, wr = v(x-h/2), v(x)
        k1 = slope(θ,w)
        k2 = slope(θ+h*k1/2,wm)
        k3 = slope(θ+h*k2/2,wm)
        k4 = slope(θ+h*k3,wr)
        θ += h*(k1+2*(k2+k3)+k4)/6
        w = wr
    end
    return 2θ/T(π)
end

function _tabletop_turns(f,b,l,x_max,steps)
    steps > 0 || throw(ArgumentError("The step count must be positive."))
    T = typeof(f)
    q = sqrt(6*(f-1))
    xmax = isnothing(x_max) ? l + max(T(10)/q, T(8)/abs(b)) : T(x_max)
    isfinite(xmax) && xmax > l || throw(ArgumentError("The truncation must exceed L."))
    n = max(steps, ceil(Int, 12*xmax*max(q,abs(b))))
    coarse = _tabletop_phase(f,b,l,xmax,n)
    fine = _tabletop_phase(f,b,l,xmax,2n)
    return fine + (fine-coarse)/15
end

"""
    forced_kdv_rotation_count(F, beta, L; x_max = nothing, steps = 800)

Count strictly positive Hessian eigenvalues by shooting the unstable
phase to the centre. Symmetry gives one crossing per quarter turn there.
The answer is an integer. Near a jump check the result under refinement.
See [Chardard et al. (2011)](@cite:Chardard2011), Section 6.

```jldoctest
julia> using MaslovEvans

julia> forced_kdv_rotation_count(1.2, -0.3, 3)
1
```
"""
function forced_kdv_rotation_count(F::Real, beta::Real, L::Real; x_max = nothing, steps = 800)
    f,b,l = _tabletop_inputs(F,beta,L)
    return max(0, ceil(Int, _tabletop_turns(f,b,l,x_max,steps))-1)
end

"""
    forced_kdv_critical_lengths(F, beta, n_max; L_step = 0.25, tol = 1e-8, steps = 800)

Bracket and refine the first `n_max` changes of rotation count.
The returned `L` is the last scan endpoint just beyond the final
crossing. Odd counts imply instability. An even positive count alone
does not decide stability. The tolerance controls the length bracket,
independently of the integration error. See [Chardard et al. (2011)](@cite:Chardard2011),
Table 1 and Section 6.

```jldoctest
julia> using MaslovEvans

julia> r = forced_kdv_critical_lengths(1.2, -0.3, 2);

julia> abs(r.critical_lengths[1] - 2.36823) < 1e-4
true
```
"""
function forced_kdv_critical_lengths(F::Real, beta::Real, n_max::Integer;
                                      L_step = 0.25, tol = 1e-8, steps = 800)
    n_max >= 0 || throw(ArgumentError("The requested count must be nonnegative."))
    f,b,l = _tabletop_inputs(F,beta,0)
    T = typeof(f)
    δ = _bench_positive(T(tol), "tol")
    spacing = T(π)/(2sqrt(6*(f-1)))
    step = min(_bench_positive(T(L_step), "L_step"), spacing/2)
    turns(x) = _tabletop_turns(f,b,x,nothing,steps)
    lengths = T[]
    y = one(T)/2
    for j in 1:n_max
        lo = l
        while y <= j
            lo = l
            l+step > l || throw(MaslovEvansError(:forced_kdv, :stagnation, "The scan step is too small."))
            l += step
            y = turns(l)
        end
        # Retain separate brackets even when one step spans several levels.
        ylo = turns(lo)
        if ylo > j
            lo = isempty(lengths) ? zero(T) : lengths[end]
            ylo = turns(lo)
        end
        hi, yhi = l, y
        while hi-lo > max(δ, 4eps(T)*max(one(T),hi))
            x = lo+(j-ylo)*(hi-lo)/(yhi-ylo)
            if min(x-lo,hi-x) < (hi-lo)/16
                x = (lo+hi)/2
            end
            z = turns(x)
            if z > j
                hi, yhi = x,z
            else
                lo, ylo = x,z
            end
        end
        push!(lengths, (lo+hi)/2)
    end
    n = ceil(Int,y)-1
    status = isodd(n) ? :odd_unstable : (n == 0 ? :zero_index : :inconclusive)
    return ForcedKdVResult(f,b,l,n,lengths,spacing,isodd(n),status)
end


# Shared frame shooting. Three nested Cayley approximations cancel the
# h² and h⁴ global errors of the symmetric implicit midpoint rule.
function _te_midpoint(B, W, x, h, count)
    d = h/count
    for i in 1:count
        A = (d/2)*B(x+(i-1)*d+d/2)
        W = (I-A) \ (W+A*W)
    end
    return W
end

function _te_step(B, W, x, h, method)
    if method === :midpoint
        a = _te_midpoint(B,W,x,h,1)
        b = _te_midpoint(B,W,x,h,2)
        c = _te_midpoint(B,W,x,h,4)
        return c + ((c-b)*16 - (b-a))/45 + (c-b)/15
    elseif method === :rk4
        A = B(x+h/2)
        k1 = B(x)*W
        k2 = A*(W+(h/2)*k1)
        k3 = A*(W+(h/2)*k2)
        k4 = B(x+h)*(W+h*k3)
        return W + (h/6)*(k1 + 2*(k2+k3) + k4)
    end
    throw(ArgumentError("Choose :midpoint or :rk4 for frame shooting."))
end

function _te_qr(W)
    Q, R = generic_qr(W; positive_diag = true)
    scale = prod(i -> R[i,i], axes(R,1))
    isfinite(scale) && real(scale) > 0 || throw(MaslovEvansError(:frame_shooting,
        :rank_loss, "The frame lost rank. Check the initial conditions and step size."))
    return Q, log(real(scale))
end

function _sl_phase(W,n)
    n == 1 && return complex(W[2],W[1])
    return generic_det(complex.(W[n+1:2n,:],W[1:n,:]))
end

function _sl_souriau(W,n)
    Z = complex.(W[n+1:2n,:],W[1:n,:])
    return Z / conj.(Z)
end

# Recover the integer part of the lifted determinant via *all* principal
# angles relative to the right boundary, including simultaneous crossings.
function _sl_endpoint(W,V,n; angle_tol = 64n*eps(eltype(W)))
    T = eltype(W)
    vals = if n == 1
        z = _sl_phase(W,n)*conj(_sl_phase(V,n))
        (z/conj(z),)
    else
        last(generic_schur(_sl_souriau(W,n)/_sl_souriau(V,n)))
    end
    total = zero(T)
    mult = 0
    gap = T(π)
    for z in vals
        a = angle(z)
        gap = min(gap,abs(a))
        if abs(a) <= angle_tol
            mult += 1
        else
            total += a < 0 ? a+2T(π) : a
        end
    end
    return total, mult, gap
end

function _sl_shoot(prob::SturmLiouvilleProblem{F,T}, λ, steps, method) where {F,T}
    steps > 0 || throw(ArgumentError("Supply a positive number of steps."))
    n = prob.n
    Q, logvol = _te_qr(prob.left_frame)
    V, logright = _te_qr(prob.right_frame)
    max(lagrangian_defect(Q),lagrangian_defect(V)) <= 64n*sqrt(eps(T)) ||
        throw(ArgumentError("Both boundary frames must be Lagrangian."))
    B = x -> _Jinv_mul(prob.C(x,λ),n)
    h = (prob.b-prob.a)/steps
    z = _sl_phase(Q,n)
    θ, _, _ = _sl_endpoint(Q,V,n)
    for j in 1:steps
        W = _te_step(B,Q,prob.a+(j-1)*h,h,method)
        if j % 8 == 0 || j == steps
            Q, inc = _te_qr(W)
            logvol += inc
        else
            Q = W
        end
        w = _sl_phase(Q,n)
        inc = angle(w*conj(z))
        abs(inc) < T(π)/2 || throw(MaslovEvansError(:sturm_liouville, :phase_resolution,
            "Increase steps to resolve the rotation of the boundary frame."; diagnostic = abs(inc)))
        θ += 2inc
        z = w
    end
    endpoint, multiplicity, gap = _sl_endpoint(Q,V,n)
    m = round(Int,(θ-endpoint)/(2T(π)))
    d = generic_det(hcat(Q,V))
    return (; λ, d, m, multiplicity, logvol = logvol+logright, Q, V, θ, gap)
end

# A root at a closed scan endpoint can drift just outside the interval on
# the shooting mesh. Compare the endpoint planes at two resolutions, in a
# basis-independent norm, before deciding whether to count a near contact.
function _sl_boundary(prob,λ,steps,method)
    T = typeof(λ)
    a = _sl_shoot(prob,λ,steps,method)
    a.gap > max(sqrt(eps(T)),inv(T(steps)^2)) && return a
    b = _sl_shoot(prob,λ,2steps,method)
    drift = norm(a.Q*transpose(a.Q) - b.Q*transpose(b.Q))
    order = method === :midpoint ? 6 : 4
    δ = max(128prob.n*eps(T), 4drift/(2^order-1))
    endpoint,multiplicity,gap = _sl_endpoint(b.Q,b.V,prob.n; angle_tol = δ)
    m = round(Int,(b.θ-endpoint)/(2T(π)))
    return merge(b,(; m,multiplicity,gap))
end

"""
    sturm_liouville_evans(prob, lambda; steps = 400, integrator = :midpoint)

Shoot the left frame to the right boundary with positive-diagonal QR.
Return `evans_value = det[W(b),V]` and the integer `maslov_index`
relative to the right boundary frame `V`. The midpoint option uses
sixth-order extrapolation. The alternative is `:rk4`. Resolve the
phase by refining the mesh before interpreting closely spaced roots.
See [Chardard (2009)](@cite:Chardard2009a), Appendix G.

```jldoctest
julia> using MaslovEvans

julia> v = [0.0; 1.0;;];

julia> p = SturmLiouvilleProblem(1, (x,z) -> [z 0; 0 1], 0, 1, v, v);

julia> sturm_liouville_evans(p, 0).evans_value ≈ 1
true
```
"""
function sturm_liouville_evans(prob::SturmLiouvilleProblem, lambda::Real;
                               steps = 400, integrator = :midpoint)
    r = _sl_shoot(prob,oftype(prob.a,lambda),steps,integrator)
    return (; evans_value = r.d*exp(r.logvol), maslov_index = r.m)
end

_sl_gap(a,b) = max(0, b.m-b.multiplicity-a.m, a.m-a.multiplicity-b.m)

function _sl_polish(shoot, a, b, tol)
    # Keep a count bracket even when the normalized determinant is small.
    # The smooth positive QR factors do not affect the secant order.
    best = abs(a.d) < abs(b.d) ? a : b
    for it in 1:2precision(a.λ)+8
        width = b.λ-a.λ
        width <= tol && return best
        x = a.λ + width/2
        if signbit(a.d) != signbit(b.d) && it % 4 != 0
            t = a.λ - a.d*width/(b.d-a.d)
            a.λ < t < b.λ && (x = t)
        end
        a.λ < x < b.λ || return best
        c = shoot(x)
        if abs(c.d) < abs(best.d)
            best = c
        end
        c.multiplicity > 0 && return c
        if _sl_gap(a,c) > 0
            b = c
        else
            a = c
        end
        best = abs(a.d) < abs(b.d) ? a : b
    end
    throw(MaslovEvansError(:sturm_liouville, :nonconvergence, "Root polishing did not converge."))
end

"""
    sturm_liouville_eigenvalues(prob, a_lam, b_lam; n_scan = 40,
        tol = nothing, steps = 400, integrator = :midpoint)

Find eigenvalues on a closed interval for a regular monotone self-adjoint
pencil with separated Lagrangian boundary conditions. Split every rotation
jump and polish isolated simple roots by safeguarded secants. Repeated
roots appear with multiplicity. The residuals use unit QR frames to avoid
overflow. Convergence refers to the finite shooting problem, whose mesh
must be checked separately. See [Chardard (2009)](@cite:Chardard2009a),
Appendix G, pages 139–140.

```jldoctest
julia> using MaslovEvans

julia> v = [0.0; 1.0;;];

julia> p = SturmLiouvilleProblem(1, (x,z) -> [z 0; 0 1], 0, 1, v, v);

julia> only(sturm_liouville_eigenvalues(p, 0, 11).eigenvalues) ≈ π^2
true
```
"""
function sturm_liouville_eigenvalues(prob::SturmLiouvilleProblem, a_lam::Real, b_lam::Real;
        n_scan = 40, tol = nothing, steps = 400, integrator = :midpoint)
    T = typeof(prob.a)
    a, b = T(a_lam), T(b_lam)
    isfinite(a) && isfinite(b) && a < b && n_scan >= 1 ||
        throw(ArgumentError("Supply increasing finite bounds and a positive scan count."))
    δ = isnothing(tol) ? 16eps(T)*max(one(T),abs(a),abs(b)) : _bench_positive(T(tol), "tol")
    shoot(x) = _sl_shoot(prob,x,steps,integrator)
    roots, residuals, indices = T[], T[], Int[]
    function record(r, count)
        for _ in 1:count
            push!(roots,r.λ)
            push!(residuals,abs(r.d))
            push!(indices,r.m)
        end
    end
    function interior(l,r)
        gap = _sl_gap(l,r)
        gap == 0 && return
        if gap == 1 && l.multiplicity == r.multiplicity == 0
            record(_sl_polish(shoot,l,r,δ),1)
            return
        end
        x = l.λ+(r.λ-l.λ)/2
        if r.λ-l.λ <= δ || !(l.λ < x < r.λ)
            record(abs(l.d) < abs(r.d) ? l : r, gap)
            return
        end
        mid = shoot(x)
        interior(l,mid)
        record(mid,mid.multiplicity)
        interior(mid,r)
    end
    l = _sl_boundary(prob,a,steps,integrator)
    record(l,l.multiplicity)
    for j in 1:n_scan
        r = j == n_scan ? _sl_boundary(prob,b,steps,integrator) : shoot(a+(b-a)*j/n_scan)
        interior(l,r)
        record(r,r.multiplicity)
        l = r
    end
    return SturmLiouvilleResult(roots,residuals,indices,true)
end


function _lt_frame(B, Q, a, x, steps, method)
    h = (x-a)/steps
    logvol = zero(h)
    for j in 1:steps
        Q = _te_step(B,Q,a+(j-1)*h,h,method)
        if j % 4 == 0 || j == steps
            Q, inc = _te_qr(Q)
            logvol += inc
        end
    end
    return Q, logvol
end

function _lt_at(B, tangent, U, S, σ, L, x, steps, method)
    T = eltype(U)
    Wm, lm = _lt_frame(B,U,-L,x,max(1,round(Int,steps*(1+x/L))),method)
    Wp, lp = _lt_frame(B,S, L,x,max(1,round(Int,steps*(1-x/L))),method)
    t = T.(collect(tangent(x)))
    length(t) == size(U,1) || throw(DimensionMismatch("Supply the full spatial tangent."))
    nt = norm(t)
    isfinite(nt) && nt > 0 || throw(ArgumentError("The tangent must be nonzero and finite."))
    # In each oriented QR frame rotate the first axis to the normalized
    # tangent. Bordering takes the cofactor in those two directions without
    # the sign ambiguity of independently chosen null-space bases.
    a = transpose(Wm)*(t/nt)
    b = transpose(Wp)*(t/nt)
    G = symplectic_pairing_matrix(Wm,Wp)
    minor = -generic_det([zero(T) transpose(b); a G])
    scale = exp(lm+lp-2L*σ)/(generic_det(hcat(S,U))*nt^2)
    return (; value = minor*scale, minor, scale,
        alignment = max(norm(t/nt-Wm*a),norm(t/nt-Wp*b)))
end

function _lt_integral(sys, tangent, L, steps)
    T = typeof(L)
    total = zero(T)
    for j in 0:2steps
        x = (j-steps)*(L/steps)
        t = T.(collect(tangent(x)))
        M = if sys.M isa AbstractMatrix
            sys.M
        elseif !isnothing(sys.M)
            applicable(sys.M,x) ? sys.M(x) : sys.M(x,zero(T))
        elseif !isnothing(sys.dC_dlambda)
            -sys.dC_dlambda(x,zero(T))
        else
            h = cbrt(eps(T))
            (sys.C(x,-h)-sys.C(x,h))/(2h)
        end
        w = (j == 0 || j == 2steps) ? 1 : (isodd(j) ? 4 : 2)
        total += w*dot(t,M*t)
    end
    return total*L/(3steps)
end

function _lt_maslov(sys, L, steps, method)
    T = typeof(L)
    if isdefined(@__MODULE__, :maslov_index)
        return maslov_index(sys,zero(T); L, steps, integrator = method,
                            straddle = true).maslov_index
    end
    # Count relative rotations at both sides of the translation eigenvalue
    # when only the compact shooting and linear algebra routines are present.
    function side(λ)
        left = split_asymptotic_subspaces(hamiltonian_B_minus(sys,λ)).U_real
        right = split_asymptotic_subspaces(hamiltonian_B_plus(sys,λ)).S_real
        prob = SturmLiouvilleProblem(sys.n,sys.C,-L,L,left,right)
        return _sl_shoot(prob,λ,2steps,method).m
    end
    δ = max(T(1)/10000, 4sqrt(eps(T)))
    return (side(-δ)+side(δ))/2
end

"""
    lazutkin_treschev(sys, u_hat_x; L = 12.0, steps = 400,
        integrator = :midpoint, match_x = 0.0, maslov_at_zero = nothing)

Compute the transverse symplectic determinant of
[Chardard and Bridges (2015)](@cite:Chardard2015), equations (6.5)–(6.6)
and (8.12). Supply the full translation tangent as a function of position.
The stable frame followed by the unstable frame has limiting volume one
after removal of the asymptotic exponentials. Thus rescaling the tangent
by a constant divides the determinant by its square and leaves the Evans
slope unchanged. Explicit polynomial Jost bases can have a different scale.

The defect measures the largest absolute change on repeating the match
at zero and at `±L/4`. The mass is `sys.M` or, if omitted, `−∂λC`.
The slope uses the minus sign in (8.12) for `C = H″ − λM`. With the
package pairing `uᵀJv`, differentiating the unnegated determinant of
the unstable-then-stable pairings instead gives the opposite slope.
A supplied half-integer index tests the
package parity convention. Use `verify_maslov_parity` for an independent
index calculation. An omitted index is reported as `NaN` with no certificate.

```jldoctest
julia> using MaslovEvans

julia> t(x) = -2sech(x)^2 .* [tanh(x), tanh(x), 1-3tanh(x)^2, 1-3tanh(x)^2];

julia> r = lazutkin_treschev(coupled_rd_system([1.0]), t; maslov_at_zero = 2.5);

julia> r.sign_T == 1 && r.parity_consistent
true
```
"""
function lazutkin_treschev(sys::HamiltonianSpatialSystem, u_hat_x; L = 12.0,
        steps = 400, integrator = :midpoint, match_x = 0.0, maslov_at_zero = nothing)
    T = float(eltype(sys.C_minus(0)))
    radius = _bench_positive(T(L), "L")
    x = T(match_x)
    steps isa Integer && steps >= 4 && abs(x) < radius ||
        throw(ArgumentError("Use at least four steps per leg and an interior matching point."))
    far = hamiltonian_B_minus(sys,zero(T))
    isapprox(far, hamiltonian_B_plus(sys,zero(T))) ||
        throw(ArgumentError("The limiting matrices of a homoclinic orbit must agree."))
    sp = split_asymptotic_subspaces(far)
    sp.k_stable == sp.k_unstable == sys.n || throw(ArgumentError("Expected a Hamiltonian splitting."))
    B = z -> hamiltonian_B(sys,z,zero(T))
    at(z,N) = _lt_at(B,u_hat_x,sp.U_real,sp.S_real,real(sp.sigma_unstable),radius,z,N,integrator)
    r = at(x,steps)
    coarse = at(x,steps÷2)
    r.alignment < T(1)/10 || throw(MaslovEvansError(:lazutkin_treschev, :tangent,
        "The supplied tangent does not lie in both propagated planes."; diagnostic = r.alignment))
    defect = zero(T)
    for z in (zero(T),-radius/4,radius/4)
        z == x && continue
        defect = max(defect,abs(at(z,steps).value-r.value))
    end
    # Estimate rank loss in the unit frames, before scaling by the often
    # very small (but nonzero) volume factor.
    noise = max(128sys.n*eps(T), abs(r.minor-coarse.minor)/4)
    transverse = abs(r.minor) > noise
    s = transverse ? Int(sign(r.value)) : 0
    mass = _lt_integral(sys,u_hat_x,radius,steps)
    # Test the supplied half-index before converting the result for storage.
    idx = something(maslov_at_zero,NaN)
    parity = s != 0 && isfinite(idx) && mod(idx,2) == (s > 0 ? 1//2 : 3//2)
    return TransversalityResult(r.value, s, transverse, -r.value*mass, mass, Float64(idx), parity, defect)
end

"""
    verify_maslov_parity(sys, u_hat_x; kwargs...)

Compare the sign of the transverse determinant with `(−1)^(I_hom−1/2)`
using the package orientation of the Maslov lift. Unless a half-index
is supplied, straddle zero independently. See
[Chardard and Bridges (2015)](@cite:Chardard2015), Theorem 11.1.

```jldoctest
julia> using MaslovEvans

julia> t(x) = -2sech(x)^2 .* [tanh(x), tanh(x), 1-3tanh(x)^2, 1-3tanh(x)^2];

julia> verify_maslov_parity(coupled_rd_system([3.0]), t; maslov_at_zero = 1.5).parity_consistent
true
```
"""
function verify_maslov_parity(sys::HamiltonianSpatialSystem, u_hat_x;
        L = 12.0, steps = 400, integrator = :midpoint, maslov_at_zero = nothing, kwargs...)
    T = float(eltype(sys.C_minus(0)))
    idx = isnothing(maslov_at_zero) ? _lt_maslov(sys,T(L),steps,integrator) : maslov_at_zero
    return lazutkin_treschev(sys,u_hat_x; L, steps, integrator, maslov_at_zero = idx, kwargs...)
end


# A uniformizing coordinate must select *oriented* modes on both sheets.
# Sorting by real part at every sample would reflect all resonances back
# onto the physical sheet and produce a cusp at the threshold.
_edge_B(sys::HamiltonianSpatialSystem,x,λ) = hamiltonian_B(sys,x,λ)
_edge_B(sys::GeneralSpatialSystem,x,λ) = sys.A(x,λ)
_edge_far(sys::HamiltonianSpatialSystem,λ,side) =
    side == 1 ? hamiltonian_B_minus(sys,λ) : hamiltonian_B_plus(sys,λ)
_edge_far(sys::GeneralSpatialSystem,λ,side) =
    side == 1 ? sys.A_minus(λ) : sys.A_plus(λ)

function _edge_direction(sys, branch, T)
    A = _edge_far(sys,branch,1)
    size(A) == (2,2) || return 1
    return real(_edge_far(sys,branch+one(T),1)[2,1]-A[2,1]) < 0 ? -1 : 1
end

# For a system with additional separated modes, select the critical member
# by continuing its signed splitting from a positive reference point. A
# fixed graph chart removes the arbitrary Schur phases and basis rotations.
function _edge_chart(A, side, γ, reference)
    S,Q,μ = generic_schur(A)
    T = real(eltype(A))
    idx = sortperm(abs.(real.(μ)))
    i,j = idx[1],idx[2]
    select = side .* real.(μ) .> 0
    if isnothing(reference)
        real(μ[i])*real(μ[j]) < 0 || throw(MaslovEvansError(:edge, :splitting,
            "The reference point must split the two critical modes."))
        slope = (μ[i]-μ[j]) * sign(real(μ[i]-μ[j]))/(2γ)
    else
        slope = reference.slope
    end
    select[i] = side*real((μ[i]-μ[j])*conj(slope*γ)) > 0
    select[j] = !select[i]
    k = count(select)
    _reorder_schur!(S,Q,select)
    V = Q[:,1:k]
    if !isnothing(reference)
        size(V) == size(reference.V) || throw(MaslovEvansError(:edge, :splitting,
            "The noncritical splitting changed along the continuation."))
        V = V / (reference.V' * V)
    end
    return (; V, slope, σ = sum(μ[select];init = zero(Complex{T})))
end

function _edge_system_eval(family, branch, direction, h, L, steps, method, match_x)
    T = real(typeof(branch))
    sample = family(zero(T))
    scalar = size(_edge_far(sample,branch,1)) == (2,2)
    ref = if !scalar
        g = max(h,eps(T)^(one(T)/6))
        ntuple(j -> _edge_chart(complex.(_edge_far(sample,branch+direction*g^2,3-2j)),
                                3-2j,g,nothing),2)
    end
    function evaluate(γ,e)
        λ = branch + direction*γ^2
        sys = family(e)
        function leg(j)
            side = 3-2j
            A = _edge_far(sys,λ,side)
            if scalar
                # On the scalar Schrödinger sheet the Jost vector is
                # analytic even at γ = 0. Never recover γ by a square root.
                expected = [0 1; γ^2 0]
                norm(A-expected) <= 128eps(T)*max(1,abs(λ),abs(branch)) ||
                    throw(ArgumentError("Expected scalar Jost rates ±γ. Check branch_sign or provide evans_eval."))
                W = reshape(Complex{T}[1,side*γ],2,1)
                σ = side*γ
            else
                chart = _edge_chart(complex.(A),side,γ,ref[j])
                W, σ = chart.V, chart.σ
            end
            x = -side*L
            Q, scale = _lt_frame(z -> _edge_B(sys,z,λ),W,x,match_x,steps,method)
            return Q, scale - σ*(match_x-x)
        end
        U, a = leg(1)
        S, b = leg(2)
        return generic_det(hcat(U,S))*exp(a+b)
    end
    function continued(γ,e)
        # A defective double eigenvalue loses precision in a generic Schur
        # solve. Interpolate the analytic determinant across the small gap.
        d = eps(T)^(one(T)/5)
        if !scalar && abs(γ) < d/2
            a = evaluate(γ-d,e)+evaluate(γ+d,e)
            b = evaluate(γ-2d,e)+evaluate(γ+2d,e)
            return (4a-b)/6
        end
        return evaluate(γ,e)
    end
    return continued
end

_edge_diff(f,x,h) = (8*(f(x+h)-f(x-h)) - (f(x+2h)-f(x-2h)))/(12h)

function _edge_root(E, e, start, deriv, h, tol, maxiter)
    γ = start
    value = E(γ,e)
    slope = deriv
    for i in 1:maxiter
        if !isfinite(slope) || iszero(slope)
            slope = (E(γ+h,e)-E(γ-h,e))/(2h)
        end
        isfinite(slope) && !iszero(slope) || break
        update = value/slope
        abs(update) <= tol*max(one(h),abs(γ)) && return γ-update
        next = γ-update
        v = E(next,e)
        slope = (v-value)/(next-γ)
        γ,value = next,v
    end
    throw(MaslovEvansError(:edge, :nonconvergence, "The continued Evans zero did not converge.";
                           iterations = maxiter, diagnostic = abs(value)))
end

"""
    edge_bifurcation_analysis(sys_of_eps, branch_point; eps_values,
        evans_eval = nothing, branch_sign = nothing, gamma_init = 0.05,
        gamma_step = 1e-4, tol = nothing, L = 18, steps = 400,
        integrator = :midpoint, match_x = 0, maxiter = 30)

Continue a simple threshold zero with `λ = branch_point + branch_sign γ²`.
The sign defaults to minus one for a scalar lower Schrödinger edge and
plus one otherwise. The physical sheet has `Re γ > 0`. The returned
`emerged_eigenvalues` include resonance locations, distinguished by the
Boolean flags. The slope is `−∂εE/∂γE` at zero.

The built-in shooting uses scalar rates `±γ` or one isolated splitting
pair with separated remaining modes in a fixed local Schur chart.
Supply `evans_eval(γ,ε)` or `evans_eval(sys,λ,γ)` for other analytic
normalizations. The callback must continue the same modes across the
edge. The coordinate and perturbation must keep the branch point fixed.
The parameter `gamma_init` gives the first root guess. Check truncation
and mesh convergence independently of the root tolerance. See
[Kapitula and Sandstede (2002)](@cite:Kapitula2002), Section 3.2, and
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Sections 9.5 and 10.4.

```jldoctest
julia> using MaslovEvans

julia> r = edge_bifurcation_analysis(identity, 1.0; eps_values = [-0.1,0.1],
           branch_sign = -1, evans_eval = (g,e) -> 3g+g^2-e);

julia> r.is_genuine_eigenvalue == [false,true] && r.predicted_slope ≈ 1/3
true
```
"""
function edge_bifurcation_analysis(sys_of_eps, branch_point::Number; eps_values,
        evans_eval = nothing, branch_sign = nothing, gamma_init = 0.05, gamma_step = 1e-4,
        tol = nothing, L = 18, steps = 400, integrator = :midpoint, match_x = 0, maxiter = 30)
    T = float(promote_type(typeof(real(branch_point)),eltype(eps_values)))
    branch = Complex{T}(branch_point)
    es = collect(T,eps_values)
    isfinite(branch) && all(isfinite,es) || throw(ArgumentError("Use finite edge parameters."))
    h = _bench_positive(T(gamma_step), "gamma_step")
    δ = isnothing(tol) ? 128eps(T) : _bench_positive(T(tol), "tol")
    g0, z = Complex{T}(gamma_init), zero(Complex{T})
    direction = if isnothing(branch_sign)
        isnothing(evans_eval) ? _edge_direction(sys_of_eps(zero(T)),branch,T) : 1
    else
        branch_sign
    end
    direction in (-1,1) || throw(ArgumentError("The branch sign must be +1 or −1."))
    steps > 0 && abs(match_x) < L && maxiter > 0 && isfinite(g0) ||
        throw(ArgumentError("Check the initial guess, interval, step count and iteration limit."))
    E = if isnothing(evans_eval)
        _edge_system_eval(sys_of_eps,branch,direction,h,T(L),steps,integrator,T(match_x))
    else
        function callback(g,e)
            v = applicable(evans_eval,g,e) ? evans_eval(g,e) :
                evans_eval(sys_of_eps(e),branch+direction*g^2,g)
            return Complex{T}(v isa Number ? v : v.value)
        end
    end
    base = E(z,zero(T))
    dg = _edge_diff(g -> E(g,zero(T)),z,h)
    de = _edge_diff(e -> E(z,e),zero(T),h)
    abs(dg) > sqrt(eps(T))*max(abs(de),abs(base)) && isfinite(dg) && isfinite(de) ||
        throw(MaslovEvansError(:edge, :multiple_zero, "The branch zero must be simple in γ."))
    abs(base/dg) <= max(sqrt(δ),h^2) || throw(MaslovEvansError(:edge, :not_a_zero,
        "The supplied edge is not a resolved Evans zero at zero perturbation.";
        diagnostic = abs(base/dg)))
    slope = -de/dg
    roots = Complex{T}[]
    for i in eachindex(es)
        e = es[i]
        guess = i == 1 ? g0 : roots[end]+slope*(e-es[i-1])
        root = iszero(e) ? z : _edge_root(E,e,guess,dg,h,δ,maxiter)
        push!(roots,root)
    end
    values = branch .+ direction .* roots.^2
    flags = Bool[real(g)>0 for g in roots]
    return EdgeBifurcationResult(branch,es,roots,values,flags,base,dg,de,slope,
        "The physical sheet contains $(count(flags)) of $(length(es)) tracked points.")
end

