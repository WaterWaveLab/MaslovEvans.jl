# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# With a prescribed tangent, complete its span in the symplectic
# orthogonal complement. Two passes also orthogonalize the frame.
function _periodic_seed(rng, n, T, plan, tangent)
    if !isnothing(plan) && isnothing(tangent)
        z = 2 .* rand(rng,T,plan.dim) .- one(T)
        return z / norm(z)
    end
    Q = zeros(T,2n,n)
    J = canonical_J(n,T)
    for j in 1:n
        u = j == 1 && !isnothing(tangent) ? Vector{T}(tangent) : 2 .* rand(rng,T,2n) .- one(T)
        length(u) == 2n || throw(DimensionMismatch("The tangent must have 2n entries."))
        for _ in 1:2, i in 1:j-1
            v = view(Q,:,i)
            w = J*v
            u .-= dot(v,u).*v .+ dot(w,u).*w
        end
        a = norm(u)
        isfinite(a) && a > 0 || throw(ArgumentError("Require a finite nonzero tangent and independent seed."))
        Q[:,j] .= u ./ a
    end
    return isnothing(plan) ? Q : frame_to_wedge(Q)
end

function _periodic_distance(a::AbstractVector, b)
    return norm(b - dot(a,b)*a)
end
_periodic_distance(A::AbstractMatrix, B) = norm(B - A*(transpose(A)*B))
_periodic_orientation(a::AbstractVector,b) = sign(dot(a,b))
_periodic_orientation(A::AbstractMatrix,B) = sign(generic_det(transpose(A)*B))

# Two independent starts distinguish attraction from a neutral identity
# map, for which every initial plane returns to itself.
function _periodic_power(sys, λ::T, period, N, max_periods, tol, plan, seed, rng, store_path) where {T}
    n = sys.n
    y = _periodic_seed(rng,n,T,plan,seed)
    z = _periodic_seed(rng,n,T,plan,seed)
    geom = _maslov_geometry(plan,n,T)
    advance = _maslov_advance(sys,λ,y,zero(T),plan,zero(T),:rk4)
    threshold = max(tol, 8n*eps(T))
    for iteration in 1:max_periods
        path = _maslov_path(sys,λ,y,zero(T),period,N,advance,geom,store_path)
        other = _maslov_path(sys,λ,z,zero(T),period,N,advance,geom,false)
        residual = max(_periodic_distance(y,path.y),_periodic_distance(path.y,other.y))
        growth = _periodic_orientation(y,path.y) * exp(path.logscale)
        converged = residual <= threshold
        if converged || iteration == max_periods
            hyperbolic = converged && isnothing(seed) && abs(growth) > one(T)+threshold
            winding = round(Int,path.turn/(2T(π)))
            return PeriodicMaslovResult{T}(λ,winding,period,iteration,converged,hyperbolic,
                growth,residual,path.lag,path.phases,path.xs)
        end
        y, z = path.y, other.y
    end
    error("No period was integrated.")
end

"""
    periodic_maslov_index(sys::HamiltonianSpatialSystem, lambda::Real;
        period = sys.period, steps_per_period = 200, max_periods = 40,
        tol = 1//10^8, method = :auto, seed_tangent = nothing,
        rng = MersenneTwister(20261230), store_path = false)

Iterate over one period at a time without forming the monodromy matrix.
The power method of [Chardard et al. (2006)](@cite:Chardard2006)
uses an exterior vector for `2n ⩽ 6` here and QR frames above that.
Two independent starts test attraction to the same plane. The expected
asymptotic ratio is `|μ₁|⁻²` for the weakest unstable multiplier.
At zero spectral parameter, a known periodic tangent removes the neutral
ambiguity and gives the rate `|μ₂|⁻¹` of [Chardard (2009)](@cite:Chardard2009a),
Section 2.3.

The residual tolerance has a floor of `8n` times machine precision.
The signed multiplier and angle path refer to the last period.
A stalled iteration returns `converged = false` and an unverified winding.
The hyperbolicity flag is numerical and remains false for a neutral
seeded orbit, even when its index converges.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [-1 0; 0 1]; period = 2);

julia> periodic_maslov_index(s, 0.0; steps_per_period = 40).hyperbolic
true
```
"""
function periodic_maslov_index(sys::HamiltonianSpatialSystem, lambda::Real;
        period = sys.period, steps_per_period = 200, max_periods = 40,
        tol = 1//10^8, method = :auto, seed_tangent = nothing,
        rng = MersenneTwister(20261230), store_path = false)
    isnothing(period) && throw(ArgumentError("Supply a period or set sys.period."))
    λ, P, N = _maslov_mesh(lambda,period,steps_per_period)
    T = typeof(λ)
    isfinite(T(tol)) && T(tol) > 0 || throw(ArgumentError("Require a positive finite tolerance."))
    max_periods isa Integer && max_periods > 0 || throw(ArgumentError("Require max_periods ⩾ 1."))
    isnothing(seed_tangent) || iszero(λ) || throw(ArgumentError("The tangent seed requires λ = 0."))
    mode = _maslov_method(method,sys.n)
    plan = mode === :exterior ? compound_plan(2sys.n,sys.n) : nothing
    return _periodic_power(sys,λ,P,N,Int(max_periods),T(tol),plan,seed_tangent,rng,store_path)
end

"""
    periodic_to_solitary_limit(sys_of_period, periods::AbstractVector, lambda::Real; kwargs...)

Follow the periodic index as the wavenumber `2π/L` decreases, as in
[Chardard (2009)](@cite:Chardard2009a), Sections 1.3 and 2.3.
Supply increasing positive periods and a system constructor taking one
period. The field `converged_limit` contains the common index of the
last two converged runs, or `nothing`. A finite plateau alone cannot
establish convergence at infinite period.

```jldoctest
julia> using MaslovEvans

julia> f = L -> HamiltonianSpatialSystem(1, (x, λ) -> [-1 0; 0 1]; period = L);

julia> periodic_to_solitary_limit(f, [2, 3], 0.0; steps_per_period = 40).converged_limit
0
```
"""
function periodic_to_solitary_limit(sys_of_period, periods::AbstractVector, lambda::Real; kwargs...)
    T = typeof(float(lambda))
    ps = collect(T,periods)
    !isempty(ps) && all(p -> isfinite(p) && p > 0, ps) && all(>(0),diff(ps)) ||
        throw(ArgumentError("Supply increasing positive finite periods."))
    results = [periodic_maslov_index(sys_of_period(P),lambda; kwargs..., period = P) for P in ps]
    indices = [r.maslov_index for r in results]
    stable = length(ps) >= 2 && results[end-1].converged && results[end].converged &&
             indices[end-1] == indices[end]
    return (; periods = ps, wavenumbers = (2T(π)) ./ ps, results, maslov_indices = indices,
            converged_limit = stable ? last(indices) : nothing)
end

# Minimize the total assignment cost by successive shortest augmenting
# paths. Column n+1 is the temporary unmatched column.
function _subangle_assignment(cost::Matrix{T}) where {T}
    n = size(cost,1)
    n == 1 && return [1]
    rowprice, colprice = zeros(T,n), zeros(T,n+1)
    matched, parent = zeros(Int,n+1), zeros(Int,n)
    for i in 1:n
        matched[n+1] = i
        used = falses(n+1)
        slack = fill(T(Inf),n)
        col = n+1
        while matched[col] != 0
            used[col] = true
            row = matched[col]
            delta, next = T(Inf), 0
            for j in 1:n
                used[j] && continue
                gap = cost[row,j]-rowprice[row]-colprice[j]
                if gap < slack[j]
                    slack[j], parent[j] = gap, col
                end
                if slack[j] < delta
                    delta, next = slack[j], j
                end
            end
            isfinite(delta) || throw(DomainError(delta,"Nonfinite subangle distance."))
            for j in 1:n+1
                if used[j]
                    rowprice[matched[j]] += delta
                    colprice[j] -= delta
                else
                    slack[j] -= delta
                end
            end
            col = next
        end
        while col != n+1
            matched[col] = matched[parent[col]]
            col = parent[col]
        end
    end
    return invperm(matched[1:n])
end

function _front_reference(ref, sys, λ::T, right) where {T}
    n = sys.n
    if ref === :stable_plus || ref === :stable_minus
        basis = ref === :stable_plus ? right :
                symplectic_asymptotic_basis(Matrix{T}(hamiltonian_B_minus(sys,λ)))
        return basis.R_inv, basis.S_basis
    end
    S = if ref === :horizontal
        Matrix{T}(I,2n,n)
    elseif ref === :vertical
        vcat(zeros(T,n,n),Matrix{T}(I,n,n))
    elseif ref isa AbstractMatrix
        size(ref) == (2n,n) || throw(DimensionMismatch("Expected a 2n × n reference frame."))
        Q, R = generic_qr(Matrix{T}(ref); positive_diag = true)
        minimum(i -> R[i,i],1:n) > 32n*eps(T)*maximum(abs,R) ||
            throw(ArgumentError("The reference frame must have full rank."))
        lagrangian_defect(Q) <= 128n*eps(T) || throw(ArgumentError("The reference must be Lagrangian."))
        Q
    else
        throw(ArgumentError("Use :stable_plus, :stable_minus, :horizontal, :vertical or a reference frame."))
    end
    return Matrix(transpose(hcat(S,canonical_J(n,T)*S))), S
end

function _front_spectrum(transform, Q)
    # A unitary Schur basis stays orthogonal at multiple eigenvalues.
    _, vectors, values = generic_schur(souriau_matrix(transform*Q))
    θ = _principal_angle.(values)
    order = sortperm(θ)
    return θ[order], vectors[:,order]
end

function _front_match(transform, Q, θ::Vector{T}, basis) where {T}
    raw, vectors = _front_spectrum(transform,Q)
    n = length(raw)
    turns = 2T(π)
    differences = [rem(raw[j]-θ[i],turns,RoundNearest) for i in 1:n, j in 1:n]
    # Oppositely moving eigenvalues can meet and exchange their order.
    # An overlap penalty then distinguishes the two analytic branches.
    overlap = abs2.(basis' * vectors)
    cost = differences.^2 .+ (one(T) .- overlap)
    permutation = _subangle_assignment(cost)
    next = [θ[i]+differences[i,permutation[i]] for i in 1:n]
    return next, vectors[:,permutation]
end

function _snap_subangles!(θ::Vector{T}) where {T}
    turn = 2T(π)
    for j in eachindex(θ)
        level = turn*round(θ[j]/turn)
        abs(θ[j]-level) <= 32length(θ)*eps(T)*max(one(T),abs(θ[j])) && (θ[j] = level)
    end
    return θ
end

# Every trial starts at the same left frame. Thus the continuous
# partial step interpolates both endpoints of the accepted discrete map.
function _refine_crossing(advance, transform, x, b, Q, θ, basis, vright, branch, level, direction)
    T = typeof(x)
    lo, hi = x, b
    vectors = vright
    for _ in 1:precision(T)+4
        mid = lo+(hi-lo)/2
        lo < mid < hi || break
        W, _ = advance(Q,x,mid-x)
        angles, V = _front_match(transform,W,θ,basis)
        f = direction*(angles[branch]-level)
        if abs(f) <= 8eps(T)*max(one(T),abs(level))
            return mid,V
        elseif f > 0
            hi, vectors = mid,V
        else
            lo = mid
        end
        hi-lo <= 8eps(T)*max(one(T),abs(mid)) && break
    end
    return hi,vectors
end

function _front_events!(points, sys, λ::T, S, advance, transform, x, b, Q, θ, V,
                        next, Vnext, start) where {T}
    turn = 2T(π)
    events = Tuple{T,Int,T,Matrix{Complex{T}}}[]
    for j in eachindex(θ)
        delta = next[j]-θ[j]
        iszero(delta) && continue
        level = turn*round(θ[j]/turn)
        if x == start && θ[j] == level
            push!(events,(x,j,delta,V))
        elseif next[j] == level
            push!(events,(b,j,delta,Vnext))
        elseif (θ[j]-level)*(next[j]-level) < 0
            t, basis = _refine_crossing(advance,transform,x,b,Q,θ,V,Vnext,j,level,sign(delta))
            push!(events,(t,j,delta,basis))
        end
    end
    sort!(events; by = first)
    i = 1
    while i <= length(events)
        t = events[i][1]
        last = i
        while last < length(events) && abs(events[last+1][1]-t) <= 128sys.n*eps(T)*max(one(T),abs(t))
            last += 1
        end
        k = last+1-i
        order = sort(events[i:last]; by = e -> e[3])
        branches = [e[2] for e in order]
        # A Souriau eigenvector for 1 is the horizontal coordinate of
        # the intersection vector, not generally its column coefficient.
        # S maps an orthonormal real basis back to the physical plane.
        G = _real_basis_from_complex(events[i][4][:,branches],k)
        X = S*G
        C = Matrix{T}(sys.C(t,λ))
        H = transpose(X)*C*X
        slopes = sort!(real.(generic_eigen(H+transpose(H); vectors = false).values))
        for l in 1:k
            speed = slopes[l]
            s = abs(speed) <= 64sys.n*eps(T)*max(one(T),maximum(abs,C)) ? 0 : Int(sign(speed))
            if s != 0 && s != sign(order[l][3])
                throw(MaslovEvansError(:conjugate_points,:unresolved_crossing,
                    "The subangle and crossing form disagree. Refine the spatial mesh."; diagnostic = t))
            end
            push!(points,SubangleCrossing(t,s,k,branches[l],speed))
        end
        i = last+1
    end
end

# Twice the endpoint contribution of Definition 9, with zero represented
# by the middle of the two adjacent open intervals.
function _front_endpoint(θ::Vector{T}) where {T}
    turn = 2T(π)
    return sum(θ) do a
        q = round(Int,a/turn)
        a == q*turn ? 2q-1 : 2floor(Int,a/turn)
    end
end

"""
    conjugate_points(sys::HamiltonianSpatialSystem, lambda::Real; L = 15,
        steps = 600, reference = :stable_plus, integrator = :midpoint)

Follow the unstable plane from the left far field, relative to the
right stable plane, the left stable plane (`:stable_minus`), a coordinate
plane (`:horizontal` or `:vertical`) or a supplied Lagrangian frame.
The rows of `subangle_paths` are continuous angles in radians and
the columns correspond to `x_grid`.

The calculation uses the symplectic coordinates of
[Chardard (2009)](@cite:Chardard2009a), Section 2.4.4, and the crossing
form of [Chardard et al. (2011)](@cite:Chardard2011a), Section 10.
Each of the `k` branches at a simultaneous crossing has a record with
multiplicity `k`. Sum the signs once per record, with half weight at
each endpoint. The method assumes isolated, resolved regular crossings.
Refine the mesh to check closely spaced intersections.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [λ-1 0; 0 1]);

julia> isempty(conjugate_points(s, 0.0; L = 2, steps = 32).conjugate_points)
true
```
"""
function conjugate_points(sys::HamiltonianSpatialSystem, lambda::Real; L = 15,
        steps = 600, reference = :stable_plus, integrator = :midpoint)
    λ, radius, N = _maslov_mesh(lambda,L,steps)
    T, n = typeof(λ), sys.n
    Bminus = Matrix{T}(hamiltonian_B_minus(sys,λ))
    Bplus = Matrix{T}(hamiltonian_B_plus(sys,λ))
    right = symplectic_asymptotic_basis(Bplus)
    left = Bminus == Bplus ? right.split : split_asymptotic_subspaces(Bminus)
    Q0 = left.U_real::Matrix{T}
    size(Q0) == (2n,n) || throw(DimensionMismatch("The unstable space must have dimension n."))
    transform, S = _front_reference(reference,sys,λ,right)
    Q, x = Q0, -radius
    advance = _maslov_advance(sys,λ,Q,x,nothing,zero(T),integrator;
                              free_rates = (left.unstable_values,right.split.unstable_values))
    θ, V = _front_spectrum(transform,Q)
    _snap_subangles!(θ)
    xs, paths = T[x], [θ]
    points = SubangleCrossing{T}[]
    lag, logscale = lagrangian_defect(Q), zero(T)
    for j in 1:N
        target = j == N ? radius : -radius + 2radius*(T(j)/N)
        x < target || throw(ArgumentError("The spatial mesh is too fine for this precision."))
        while x < target
            b = target
            while true
                h = b-x
                if !_maslov_too_wide(sys,λ,x,h,1)
                    W, scale = advance(Q,x,h)
                    next, basis = _front_match(transform,W,θ,V)
                    if maximum(abs,next-θ) < T(π)/2
                        _snap_subangles!(next)
                        _front_events!(points,sys,λ,S,advance,transform,x,b,Q,θ,V,next,basis,-radius)
                        push!(xs,b)
                        push!(paths,next)
                        lag = max(lag,lagrangian_defect(W))
                        logscale += scale
                        x, Q, θ, V = b, W, next, basis
                        break
                    end
                end
                b = x+h/2
                x < b || throw(MaslovEvansError(:conjugate_points,:unresolved_angle,
                    "The subangles cannot be resolved at this precision."; diagnostic = x))
            end
        end
    end
    twice = sum(c -> (abs(c.x) == radius ? 1 : 2)*c.sign, points; init = 0)
    twice == _front_endpoint(last(paths))-_front_endpoint(first(paths)) ||
        throw(MaslovEvansError(:conjugate_points,:unresolved_crossing,
            "The signed intersections disagree with the endpoint phases. Refine the mesh."))
    # For a front the stable and unstable far-field rates can differ.
    logscale -= radius*(real(left.sigma_unstable)+right.sigma_unstable)
    D = generic_det(hcat(Q,right.S_basis))*exp(logscale)
    Bminus == Bplus && (D /= generic_det(hcat(Q0,right.S_basis)))
    return FrontMaslovResult{T}(λ,twice//2,points,xs,reduce(hcat,paths),sum.(paths),D,lag)
end

"""
    front_maslov_index(sys::HamiltonianSpatialSystem, lambda::Real; kwargs...)

Compute the relative index of an open Lagrangian path with the half
endpoint weights of [Robbin and Salamon (1993)](@cite:Robbin1993).
The sign follows the increasing Souriau angle in
[Chardard (2009)](@cite:Chardard2009a), Definition 9 and Proposition 5.
The keywords are those of `conjugate_points`. For unequal far fields
the Evans value uses the oriented far-field bases, without pulse parity.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [-2-tanh(x) 0; 0 1]);

julia> front_maslov_index(s, 0.0; L = 5, steps = 80).maslov_index
0.0
```
"""
front_maslov_index(sys::HamiltonianSpatialSystem, lambda::Real; kwargs...) =
    conjugate_points(sys,lambda; kwargs...)
