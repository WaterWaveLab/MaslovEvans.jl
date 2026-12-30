# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The spectral parameter fixes the arithmetic, including the spatial mesh.
function _maslov_mesh(λ, L, steps)
    T = typeof(float(λ))
    isfinite(λ) || throw(ArgumentError("Require a finite spectral parameter."))
    isfinite(T(L)) && T(L) > 0 || throw(ArgumentError("Require a finite positive length."))
    steps isa Integer && steps > 0 || throw(ArgumentError("Require a positive number of steps."))
    return T(λ), T(L), Int(steps)
end

function _monotonicity_verdict(lo::T, hi::T, has_pos, has_neg, symmetric) where {T}
    status = if !symmetric || (has_pos && has_neg)
        :indefinite
    elseif has_pos
        :positive_semidefinite
    elseif has_neg
        :negative_semidefinite
    else
        :zero
    end
    valid = status in (:positive_semidefinite, :negative_semidefinite)
    summary = if !symmetric
        "The derivative fails the symmetry test."
    elseif valid
        "The sampled derivative has one sign. Exact counting assumes this throughout the gap."
    elseif status == :zero
        "The sampled derivative vanishes. No crossing direction is resolved."
    else
        "Both signs occur. The net index change gives only a lower bound."
    end
    return MonotonicityVerdict(status, lo, hi, valid, summary)
end

"""
    check_monotonicity(sys::HamiltonianSpatialSystem, xs::AbstractVector, lambda::Real; fd_step = nothing)

Test symmetry and the extremal eigenvalues of `∂λ C` at the supplied
positions. Each sample uses its own matrix scale to resolve signs and
symmetry. The derivative callback takes precedence over centred
differences. Opposite signs or failed symmetry give `:indefinite`.
A zero derivative supplies no crossing direction. The verdict tests
samples only. Exact counting requires the sign hypothesis throughout
the spectral gap in [Chardard (2009)](@cite:Chardard2009a), Appendix C.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> check_monotonicity(s, [-1, 0, 1], 0.0).status
:positive_semidefinite
```
"""
function check_monotonicity(sys::HamiltonianSpatialSystem, xs::AbstractVector, lambda::Real;
                            fd_step = nothing)
    isempty(xs) && throw(ArgumentError("Supply at least one spatial point."))
    λ = float(lambda)
    T = typeof(λ)
    isfinite(λ) || throw(ArgumentError("Require a finite spectral parameter."))
    fd = isnothing(sys.dC_dlambda)
    h = isnothing(fd_step) ? cbrt(eps(T))*max(one(T),abs(λ)) : T(fd_step)
    if fd && !(isfinite(h) && h > 0 && λ-h < λ < λ+h)
        throw(ArgumentError("Require a positive, resolvable finite difference step."))
    end
    lo, hi = T(Inf), T(-Inf)
    has_pos = has_neg = false
    symmetric = true
    for x in xs
        isfinite(T(x)) || throw(ArgumentError("Require finite spatial points."))
        D = if fd
            A, B = sys.C(T(x),λ+h), sys.C(T(x),λ-h)
            (A-B) / (2h)
        else
            sys.dC_dlambda(T(x),λ)
        end
        size(D) == (2sys.n,2sys.n) || throw(DimensionMismatch("Expected a 2n × 2n derivative."))
        M = Matrix{T}(D)
        all(isfinite,M) || throw(DomainError(x,"The parameter derivative must be finite."))
        local_tol = 32sys.n*eps(T)*max(one(T),maximum(abs,M))
        symmetric &= maximum(abs,M-transpose(M)) <= local_tol
        vals = generic_eigen((M+transpose(M))/2; vectors = false).values
        local_lo, local_hi = extrema(real,vals)
        has_pos |= local_hi > local_tol
        has_neg |= local_lo < -local_tol
        lo, hi = min(lo,local_lo), max(hi,local_hi)
    end
    return _monotonicity_verdict(lo, hi, has_pos, has_neg, symmetric)
end

function _pulse_data(sys, λ::T) where {T}
    B = Matrix{T}(hamiltonian_B_minus(sys,λ))
    size(B) == (2sys.n,2sys.n) || throw(DimensionMismatch("Wrong far-field dimension."))
    B == Matrix{T}(hamiltonian_B_plus(sys,λ)) ||
        throw(ArgumentError("Distinct far fields require front_maslov_index."))
    sp = split_asymptotic_subspaces(B)
    sp.k_unstable == sys.n || throw(MaslovEvansError(:maslov_index,:asymmetric_split,
        "The Hamiltonian splitting must have equal dimensions."))
    return sp.U_real::Matrix{T}, sp.S_real::Matrix{T}, real(sp.sigma_unstable), sp.unstable_values
end

function _maslov_method(method, n)
    method === :auto && return n <= 3 ? :exterior : :qr
    method in (:exterior,:qr) || throw(ArgumentError("Choose :auto, :exterior or :qr."))
    return method
end

# Work in the physical coordinate. After a rejected trial the public
# constructor restores the clock and all stages at the left endpoint.
function _maslov_stepper(problem, method, state, x0::T) where {T}
    cache = Ref(WaveTimeSteppers.TimeStepper(problem,state; method, start_time = x0))
    return function (y,x,h)
        t = T(WaveTimeSteppers.current_time(cache[]))
        if abs(t-x) > 4eps(T)*max(one(T),abs(x))
            cache[] = WaveTimeSteppers.TimeStepper(problem,y; method, start_time = x)
        end
        WaveTimeSteppers.step!(y,cache[],h)
        return y
    end
end

function _maslov_runge_kutta(rhs!, integrator, y, x0)
    method = if integrator === :rk4
        WaveTimeSteppers.ClassicalRK4()
    elseif integrator === :dp54
        WaveTimeSteppers.LawsonDP54()
    else
        throw(ArgumentError("Choose :rk4, :dp54, :midpoint or :stiefel_rkmk4 (frames only)."))
    end
    problem = WaveTimeSteppers.SemilinearProblem(rhs!, WaveTimeSteppers.NoLinear())
    return _maslov_stepper(problem,method,y,x0)
end

function _maslov_midpoint(B,Y,h)
    A = (h/2) * B
    return (I - A) \ (Y + A*Y)
end

# Return the new normalized representative and the log of the positive
# scale removed in this step. The exterior generator already contains −σI.
function _maslov_advance(sys, λ::T, U, x0, plan::ExteriorAlgebraPlan, σ, integrator) where {T}
    raw = if integrator === :midpoint
        function (y,x,h)
            B = Matrix{T}(hamiltonian_B(sys,x+h/2,λ))
            K = compound_matrix(B,sys.n; plan)
            return _maslov_midpoint(K - σ*I, y, h)
        end
    else
        function rhs!(du,u,t)
            compound_action!(du,plan,hamiltonian_B(sys,T(t),λ),u)
            du .-= σ .* u
            return du
        end
        _maslov_runge_kutta(rhs!,integrator,U,x0)
    end
    return function (y,x,h)
        u = raw(copy(y),x,h)
        a = norm(u)
        isfinite(a) && a > 0 || throw(MaslovEvansError(:exterior,:rank_loss,
            "The exterior representative vanished or overflowed. Reduce the step."; diagnostic = a))
        u ./= a
        return u, log(a)
    end
end

# The free discrete propagator has multiplier r(μh), not exp(μh).
# Dividing by its own scaled determinant prevents a spurious dependence
# on the length of the constant tails, especially for midpoint stepping.
function _free_log_error(rates,h,integrator)
    error = zero(h)
    for μ in rates
        z = μ*h
        r = if integrator === :midpoint
            (1+z/2)/(1-z/2)
        elseif integrator === :rk4
            1 + z*(1 + z/2*(1 + z/3*(1 + z/4)))
        else
            # The fifth-order member of the WaveTimeSteppers DP54 pair.
            1 + z*(1 + z/2*(1 + z/3*(1 + z/4*(1 + z/5*(1 + z/5)))))
        end
        error += log(abs(r))-real(z)
    end
    return error
end

function _maslov_advance(sys, λ::T, Q, x0, ::Nothing, σ, integrator;
                         free_rates = nothing) where {T}
    if integrator === :stiefel_rkmk4
        field! = (A,W,t) -> copyto!(A,hamiltonian_B(sys,T(t),λ))
        problem = WaveTimeSteppers.StiefelProblem(field!; symplectic = true, track_R = true)
        state = (Q, zeros(T,sys.n))
        flow! = _maslov_stepper(problem,WaveTimeSteppers.StiefelRKMK4(),state,x0)
        return function (y,x,h)
            q, logs = flow!((copy(y),zeros(T,sys.n)),x,h)
            return q, sum(logs)-σ*h
        end
    end
    raw = if integrator === :midpoint
        (y,x,h) -> _maslov_midpoint(Matrix{T}(hamiltonian_B(sys,x+h/2,λ)), y, h)
    else
        rhs! = (du,u,t) -> mul!(du,hamiltonian_B(sys,T(t),λ),u)
        _maslov_runge_kutta(rhs!,integrator,Q,x0)
    end
    return function (y,x,h)
        q, R = generic_qr(raw(copy(y),x,h); positive_diag = true)
        scale = -σ*h
        for j in axes(R,1)
            R[j,j] > 0 || throw(MaslovEvansError(:qr,:rank_loss,"The propagated frame lost rank."))
            scale += log(R[j,j])
        end
        if !isnothing(free_rates)
            rates = x+h/2 < 0 ? first(free_rates) : last(free_rates)
            scale -= _free_log_error(rates,h,integrator)
        end
        return q, scale
    end
end

_maslov_phase(::Nothing,y) = maslov_angle_unit(y)
_maslov_phase(c,y) = _unit_phase(_maslov_det(c,y))
_maslov_errors(::Nothing,y,n) = (lagrangian_defect(y),orthogonality_defect(y))
_maslov_errors(rel,y::AbstractVector,n) = (_plucker_defect(y,n,rel).total,zero(eltype(y)))
_maslov_errors(::Nothing,y::AbstractVector,n) = (_plucker_defect(y,n,nothing).total,zero(eltype(y)))

function _maslov_geometry(plan, n, T)
    isnothing(plan) && return (; c = nothing, relations = nothing)
    return (; c = _maslov_coefficients(plan.basis,n,T), relations = _plucker_relations(n))
end

# Testing a wrapped phase difference alone cannot detect a full turn.
# Bound the sampled angular speed as well, using |κ′| ⩽ 2n ‖B‖₂.
function _maslov_too_wide(sys,λ,x,h,n)
    B = hamiltonian_B(sys,x+h/2,λ)
    bound = sqrt(opnorm(B,1)*opnorm(B,Inf))
    return n*abs(h)*bound > oftype(λ,π)/2
end

function _maslov_path(sys, λ::T, y, left, right, steps, advance, geometry, store_path) where {T}
    n = sys.n
    u = _maslov_phase(geometry.c,y)
    start = _principal_angle(u)
    xs = store_path ? T[left] : T[]
    phases = store_path ? T[start] : T[]
    lag, orth = _maslov_errors(geometry.relations,y,n)
    turn = logscale = zero(T)
    ambiguous = false
    x = left
    for j in 1:steps
        target = j == steps ? right : left + (right-left)*(T(j)/steps)
        x < target || throw(ArgumentError("The mesh is too fine for the working precision."))
        while x < target
            b = target
            while true
                h = b-x
                if !_maslov_too_wide(sys,λ,x,h,n)
                    next, scale = advance(y,x,h)
                    v = _maslov_phase(geometry.c,next)
                    δ = _principal_angle(v*conj(u))
                    ambiguous |= abs(δ) > 3T(π)/4
                    if abs(δ) < T(π)/2
                        y, u, x = next, v, b
                        turn += δ
                        logscale += scale
                        dl, dq = _maslov_errors(geometry.relations,y,n)
                        lag, orth = max(lag,dl), max(orth,dq)
                        if store_path
                            push!(xs,x)
                            push!(phases,start+turn)
                        end
                        break
                    end
                end
                b = x+h/2
                x < b || throw(MaslovEvansError(:maslov_index,:unresolved_angle,
                    "The Maslov phase cannot be resolved at this precision."; diagnostic = x))
            end
        end
    end
    return (; y, logscale, turn, ambiguous, xs, phases, lag, orth)
end

function _maslov_pulse(sys, lambda, method; L, steps, integrator, store_path, check_mono)
    λ, radius, N = _maslov_mesh(lambda,L,steps)
    T, n = typeof(λ), sys.n
    Q, S, σ, rates = _pulse_data(sys,λ)
    plan = method === :exterior ? compound_plan(2n,n) : nothing
    geom = _maslov_geometry(plan,n,T)
    y0 = isnothing(plan) ? Q : frame_to_wedge(Q)
    V = isnothing(plan) ? S : frame_to_wedge(S)
    advance = if isnothing(plan)
        _maslov_advance(sys,λ,y0,-radius,plan,σ,integrator; free_rates = (rates,rates))
    else
        _maslov_advance(sys,λ,y0,-radius,plan,σ,integrator)
    end
    path = _maslov_path(sys,λ,y0,-radius,radius,N,advance,geom,store_path)
    # Divide by the free pairing in the same column order. Interchanging
    # the two n-planes in only one of the two determinants changes odd n.
    pairing = if isnothing(plan)
        generic_det(hcat(path.y,V)) / generic_det(hcat(y0,V))
    else
        wedge_pairing(path.y,V,2n,n) / wedge_pairing(y0,V,2n,n)
    end
    D = pairing * exp(path.logscale)
    idx = round(Int,path.turn/(2T(π)))
    parity = isfinite(D) && sign(D) == (isodd(idx) ? -1 : 1)
    verdict = check_mono ? check_monotonicity(sys,range(-radius,radius; length = N+1),λ) : nothing
    result = MaslovResult{T}(λ,idx,D,method,parity,path.lag,path.orth,false,0,path.xs,path.phases,verdict)
    near_jump = path.ambiguous || abs(path.turn-2T(π)*idx) > 3T(π)/4
    return result, near_jump
end

"""
    maslov_evans_exterior(sys::HamiltonianSpatialSystem, lambda::Real;
        L = 15, steps = 600, integrator = :rk4, store_path = false, check_mono = false)

Propagate the unstable exterior vector on `[−L,L]` with the far-field
growth subtracted. The signed Evans value divides by the free wedge
pairing. Its limit is one under Hypothesis 4 of
[Chardard (2009)](@cite:Chardard2009a), Section 2.4. The reported defect is
the largest Plücker or isotropy residual on normalized representatives.
The stored angles are continuous lifts in radians. Use `maslov_index`
to straddle point spectrum.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> maslov_evans_exterior(s, 0.0; L = 2, steps = 32).evans_value ≈ 1
true
```
"""
function maslov_evans_exterior(sys::HamiltonianSpatialSystem, lambda::Real;
        L = 15, steps = 600, integrator = :rk4, store_path = false, check_mono = false)
    return first(_maslov_pulse(sys,lambda,:exterior; L, steps, integrator, store_path, check_mono))
end

"""
    maslov_evans_qr(sys::HamiltonianSpatialSystem, lambda::Real;
        L = 15, steps = 600, integrator = :midpoint, store_path = false, check_mono = false)

Track a real unstable frame by positive-diagonal QR on `[−L,L]`.
The midpoint map is symplectic. The alternatives `:rk4` and
`:stiefel_rkmk4` use WaveTimeSteppers, the latter evolving a Lagrangian
frame and its logarithmic growth together. Each discrete QR step divides
the scaled volume by the corresponding scaled free volume on the same
mesh, so constant tails contribute no growth error. The defects are
maxima over the path.
See [Chardard et al. (2011)](@cite:Chardard2011a), Section 9.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> maslov_evans_qr(s, 0.0; L = 2, steps = 32).parity_ok
true
```
"""
function maslov_evans_qr(sys::HamiltonianSpatialSystem, lambda::Real;
        L = 15, steps = 600, integrator = :midpoint, store_path = false, check_mono = false)
    return first(_maslov_pulse(sys,lambda,:qr; L, steps, integrator, store_path, check_mono))
end

# A nearby, resolved zero can be on the wrong side of the original
# discretization. In that case return a consistent, refined central run.
function _resolve_side(sys,r,L,N,scheme,side)
    for _ in 1:8
        r.parity_ok && r.maslov_index == side && return r
        r, _ = _maslov_pulse(sys,r.lambda,r.method; L, steps = N, integrator = scheme,
                             store_path = !isempty(r.x_grid), check_mono = !isnothing(r.monotonicity))
        N *= 2
    end
    r.parity_ok && r.maslov_index == side && return r
    throw(MaslovEvansError(:maslov_index,:unresolved_side,
        "The central index is unresolved. Increase the domain or precision."; diagnostic = r.lambda))
end

# A small product of many nonzero transmission factors alone is poor
# evidence of a root. A true central zero should decay under mesh
# refinement until limited by roundoff or by the finite spatial domain.
function _maslov_straddle(sys, result::MaslovResult{T}, L, steps, δ, attempts, expected, scheme) where {T}
    λ = result.lambda
    N = max(2steps, ceil(Int,80L))
    probe = z -> maslov_evans_qr(sys,z; L, steps = N, integrator = :rk4)
    for iteration in 1:attempts
        λ-δ < λ < λ+δ || break
        sides = try
            probe(λ-δ), probe(λ+δ)
        catch err
            err isa MaslovEvansError && err.reason === :non_hyperbolic || rethrow()
            δ /= 2
            continue
        end
        a, b = sides
        jump = abs(Int(b.maslov_index)-Int(a.maslov_index))
        if jump == 0 && isnothing(expected)
            return _resolve_side(sys,result,L,N,scheme,a.maslov_index)
        end
        if jump > 0 && a.parity_ok && b.parity_ok &&
           (isnothing(expected) || jump == expected)
            outer = min(abs(a.evans_value),abs(b.evans_value))
            noise = outer*min(one(T)/8,(32eps(T)*max(one(T),abs(λ))/δ)^jump)
            mid = probe(λ)
            centered = true
            for refinement in (2,4)
                fine = maslov_evans_qr(sys,λ; L, steps = refinement*N, integrator = :rk4)
                error = abs(mid.evans_value-fine.evans_value)
                centered = abs(fine.evans_value) <= min(outer/8,error/4+noise)
                mid = fine
                centered || break
            end
            if centered
                idx = (Int(a.maslov_index)+Int(b.maslov_index))//2
                return MaslovResult{T}(λ,idx,result.evans_value,result.method,true,
                    result.lagrangian_defect,result.orthogonality_defect,true,jump,
                    result.x_grid,result.angles_path,result.monotonicity)
            elseif isnothing(expected)
                return _resolve_side(sys,result,L,N,scheme,mid.maslov_index)
            end
        end
        δ /= 2
    end
    isnothing(expected) && return result
    throw(MaslovEvansError(:maslov_index,:unresolved_multiplicity,
        "The one-sided indices did not resolve the requested multiplicity.";
        iterations = attempts, diagnostic = δ))
end

"""
    maslov_index(sys::HamiltonianSpatialSystem, lambda::Real; method = :auto,
        L = 15, steps = 600, straddle = true, eps_init = 1//1000,
        max_straddle = 12, expected_multiplicity = nothing, kwargs...)

Compute the pulse index with exterior algebra for `2n ⩽ 6` and QR
otherwise. Specify `:exterior` or `:qr` to override the choice.
Additional keywords select `integrator`, `store_path` and `check_mono`.

Near a zero or an ambiguous turn, compare finer frame solutions at
`λ ± ε` and halve the spectral offset as needed. The average gives the
index at an isolated eigenvalue under the sign condition of
[Chardard (2009)](@cite:Chardard2009a), Section 2.4.3. On a straddle
`parity_ok` refers to both sides and the path and Evans value still
refer to the centre. Without monotonicity the absolute jump measures
net crossings only. An unresolved requested multiplicity raises an error.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> maslov_index(s, 0.0; L = 2, steps = 32).maslov_index
0.0
```
"""
function maslov_index(sys::HamiltonianSpatialSystem, lambda::Real; method = :auto,
        L = 15, steps = 600, straddle = true, eps_init = 1//1000, max_straddle = 12,
        expected_multiplicity = nothing, integrator = nothing, store_path = false, check_mono = false)
    λ, radius, N = _maslov_mesh(lambda,L,steps)
    T = typeof(λ)
    method = _maslov_method(method,sys.n)
    scheme = something(integrator,method === :qr ? :midpoint : :rk4)
    if straddle
        isfinite(T(eps_init)) && eps_init > 0 && max_straddle isa Integer && max_straddle > 0 ||
            throw(ArgumentError("Supply a positive straddling offset and iteration count."))
        isnothing(expected_multiplicity) || (expected_multiplicity isa Integer && expected_multiplicity > 0) ||
            throw(ArgumentError("Expected multiplicity must be a positive integer."))
    end
    r, jump = _maslov_pulse(sys,λ,method; L = radius, steps = N, integrator = scheme, store_path, check_mono)
    order = scheme === :midpoint ? 2 : 4
    small = abs(r.evans_value) <= max(128eps(T), min(one(T)/100, (2radius/N)^order))
    if straddle && (small || jump || !r.parity_ok || !isnothing(expected_multiplicity))
        return _maslov_straddle(sys,r,radius,N,T(eps_init),max_straddle,expected_multiplicity,scheme)
    end
    return r
end

"""
    maslov_sweep(sys::HamiltonianSpatialSystem, lambdas::AbstractVector; kwargs...)

Evaluate the staircase in the order supplied, retaining each Evans value
and diagnostic. The direction depends on the sign of `∂λ C` as in
[Chardard (2009)](@cite:Chardard2009a), Appendix C.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> all(r -> r.parity_ok, maslov_sweep(s, [-1.0, 0.0]; L = 2, steps = 32))
true
```
"""
function maslov_sweep(sys::HamiltonianSpatialSystem, lambdas::AbstractVector; kwargs...)
    return MaslovResult[maslov_index(sys,λ; kwargs...) for λ in lambdas]
end

"""
    count_eigenvalues_maslov(sys::HamiltonianSpatialSystem, a::Real, b::Real; kwargs...)

Count eigenvalues with multiplicity in a common spectral gap. The
absolute index difference gives a lower bound by Propositions 34 and
35 of [Chardard (2009)](@cite:Chardard2009a). The flag `exact` assumes
resolved endpoints outside the spectrum and a consistent derivative
sign throughout the interval. Sampling nine equally spaced parameter
values cannot prove monotonicity for a nonlinear pencil. A sign change
between samples may go undetected.

The returned indices give `change = maslov_b - maslov_a`. If either
endpoint is straddled, the result has `exact = false` and
`lower_bound = ceil(Int, abs(change))`, including any half step at the
boundary. The field `count` reports this lower bound whenever `exact` is
false. Inspect `monotonicity` for the sampled sign verdict.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> count_eigenvalues_maslov(s, -1.0, 0.0; L = 2, steps = 32).count
0
```
"""
function count_eigenvalues_maslov(sys::HamiltonianSpatialSystem, a::Real, b::Real;
                                  L = 15, steps = 600, kwargs...)
    a < b || throw(ArgumentError("Require a < b."))
    λa, λb = promote(float(a),float(b))
    T = typeof(λa)
    xgrid = range(-T(L),T(L); length = steps+1)
    ra = maslov_index(sys,λa; L, steps, kwargs...)
    rb = maslov_index(sys,λb; L, steps, kwargs...)
    checks = [check_monotonicity(sys,xgrid,λ) for λ in range(λa,λb; length = 9)]
    lo = minimum(v -> v.min_eigenvalue, checks)
    hi = maximum(v -> v.max_eigenvalue, checks)
    # Keep each resolved sign across the parameter sweep as well.
    failed = findfirst(v -> v.status === :indefinite, checks)
    verdict = if isnothing(failed)
        has_pos = any(v -> v.status === :positive_semidefinite, checks)
        has_neg = any(v -> v.status === :negative_semidefinite, checks)
        _monotonicity_verdict(lo,hi,has_pos,has_neg,true)
    else
        MonotonicityVerdict(:indefinite,lo,hi,false,checks[failed].summary)
    end
    maslov_a, maslov_b = ra.maslov_index, rb.maslov_index
    change = maslov_b-maslov_a
    consistent = verdict.status === :positive_semidefinite ? change >= 0 : change <= 0
    exact = verdict.exact_count_valid && all(v -> v.exact_count_valid, checks) && consistent &&
            !ra.straddled && !rb.straddled && ra.parity_ok && rb.parity_ok
    lower_bound = ceil(Int,abs(change))
    return (; count = lower_bound, exact, lower_bound, maslov_a, maslov_b, monotonicity = verdict)
end
