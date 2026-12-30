# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Analytic continuation of the end spaces. The right frame is kept in its
# transported coordinates. Its left inverse also annihilates the complement.

function _ev_nodes(points)
    isempty(points) && throw(ArgumentError("Supply at least one spectral parameter."))
    T = _real_scalar_type(mapreduce(typeof, promote_type, points))
    z = collect(Complex{T}, points)
    all(isfinite, z) || throw(ArgumentError("Spectral parameters must be finite."))
    return z
end

function _ev_projection(A, z, side, k, tol)
    split = split_asymptotic_subspaces(Matrix{typeof(z)}(A(z)); tol)
    P, R, L = side === :unstable ?
        (split.P_unstable, split.U_basis, split.U_left) :
        (split.P_stable, split.S_basis, split.S_left)
    if k !== nothing && size(R, 2) != k
        throw(MaslovEvansError(:kato_track_subspace, :dimension_change,
            "Expected $k $side modes at $z and found $(size(R, 2))."))
    end
    return P, R, L
end

# Kato I.(4.38) restricted to the initial range. The squared projection
# difference commutes with both projections, including for oblique splits.
function _ev_intertwine(P, Q, R)
    T = real(eltype(R))
    D = (Q - P)^2
    norm(D) <= one(T)/4 || return nothing
    term = Q * R
    Y = copy(term)
    for j in 1:precision(T)
        term = (T(2j - 1) / T(2j)) * (D * term)
        Y .+= term
        norm(term) <= eps(T) * norm(Y) && return Y
    end
    throw(MaslovEvansError(:kato_track_subspace, :maxiter,
        "The local inverse square root did not converge."))
end

# The algebraic transformation in Kato II.(4.18) is reversible and has
# second order as an ODE step. Two half steps cancel the cubic local error
# of a full step by extrapolation. Every term lies in the final range.
function _ev_transport(project, a, b, P, Q, R, depth = 0)
    a == b && return copy(R)
    d = a + (b - a)/2
    M = project(d)
    whole = _ev_intertwine(P, Q, R)
    half = _ev_intertwine(P, M, R)
    if whole !== nothing && half !== nothing
        fine = _ev_intertwine(M, Q, half)
        fine === nothing || return Q * (fine + (fine - whole)/3)
    end
    depth < 20 && a != d && b != d ||
        throw(MaslovEvansError(:kato_track_subspace, :no_transport,
            "The projections could not be connected near $d. Check the spectral gap."))
    mid = _ev_transport(project, a, d, P, M, R, depth + 1)
    return _ev_transport(project, d, b, M, Q, mid, depth + 1)
end

"""
    kato_track_subspace(A_inf_fn, lambdas; side = :unstable,
        k_expected = nothing, method = :continuous, tol = nothing) -> KatoBasisPath

Continue the `:unstable` or `:stable` spectral subspace along the supplied
nodes. The ordered Schur projection `P` must have constant rank and remain
separated from the imaginary axis, with `tol` passed to
[`split_asymptotic_subspaces`](@ref). Collisions inside one group are allowed.

The continuous method approximates `R′ = [P′,P]R` by extrapolated local
transformations from [Kato (1995)](@cite:Kato1995), Section II.4.2,
equations (4.9) and (4.18). The latter intertwines two nearby projections
exactly, while the path still requires spectral projections at
intermediate parameter values. The first-order `:discrete` method simply
projects the preceding frame. The dual rows satisfy `LR = I` and `RL = P`,
as in [Humpherys and Zumbrun (2006)](@cite:Humpherys2006a), Section 2.2.

Pass each `right_bases[j]` directly to a shooting method. Its determinant
scale is already included. The corresponding `gamma_factors[j]` gives
`det(QᴴR)` for a positive-diagonal QR factorization if using `Q` instead.
The final residual `analytic_defect = ‖P R − R‖` checks range membership.
Check the returned basis separately for closure on a contractible loop.

```jldoctest
julia> using MaslovEvans

julia> path = kato_track_subspace(z -> [1 z; 0 -1], [0.0, 0.2, 0.0]);

julia> path.analytic_defect < 1e-12 && path.right_bases[1] ≈ path.right_bases[end]
true
```
"""
function kato_track_subspace(A_inf_fn, lambdas::AbstractVector; side = :unstable,
                             k_expected = nothing, method = :continuous, tol = nothing)
    side in (:unstable, :stable) || throw(ArgumentError("Choose :stable or :unstable."))
    method in (:continuous, :discrete) || throw(ArgumentError("Choose :continuous or :discrete."))
    tol === nothing || (isfinite(tol) && tol >= 0) ||
        throw(ArgumentError("The spectral tolerance must be finite and nonnegative."))
    z = _ev_nodes(lambdas)
    P, R, L = _ev_projection(A_inf_fn, first(z), side, k_expected, tol)
    k = size(R, 2)
    k > 0 || throw(MaslovEvansError(:kato_track_subspace, :empty_subspace,
        "The requested spectral group is empty."))
    projections = [P]
    right, left, gamma = [R], [L], [one(eltype(z))]
    project = t -> first(_ev_projection(A_inf_fn, t, side, k, tol))
    for j in 2:length(z)
        Q, _, dual = _ev_projection(A_inf_fn, z[j], side, k, tol)
        R = method === :discrete ? Q * R :
            _ev_transport(project, z[j-1], z[j], P, Q, R)
        F = lu(dual * R; check = false)
        issuccess(F) && all(isfinite, R) ||
            throw(MaslovEvansError(:kato_track_subspace, :rank_deficient,
                "Transport lost rank at node $j. Refine the path."))
        push!(right, R)
        push!(left, F \ dual)
        push!(projections, Q)
        _, H = generic_qr(R; positive_diag = true)
        push!(gamma, prod(H[i, i] for i in 1:k))
        P = Q
    end
    return KatoBasisPath(z, right, left, projections, gamma, norm(P * R - R), side)
end

# Common conventions for matching. Only the spectral parameter sets the
# precision, so a default Float64 truncation length cannot widen Float32.
_ev_minus(sys::GeneralSpatialSystem, λ) = sys.A_minus(λ)
_ev_plus(sys::GeneralSpatialSystem, λ) = sys.A_plus(λ)
_ev_matrix(sys::GeneralSpatialSystem, x, λ) = sys.A(x, λ)
_ev_dims(sys::GeneralSpatialSystem) = (sys.dim, sys.k_unstable, sys.k_stable)
_ev_minus(sys::HamiltonianSpatialSystem, λ) = hamiltonian_B_minus(sys, λ)
_ev_plus(sys::HamiltonianSpatialSystem, λ) = hamiltonian_B_plus(sys, λ)
_ev_matrix(sys::HamiltonianSpatialSystem, x, λ) = hamiltonian_B(sys, x, λ)
_ev_dims(sys::HamiltonianSpatialSystem) = (2sys.n, sys.n, sys.n)

function _ev_endpoints(sys, λ, left_init, right_init)
    m, ku, ks = _ev_dims(sys)
    A = Matrix{typeof(λ)}(_ev_minus(sys, λ))
    B = Matrix{typeof(λ)}(_ev_plus(sys, λ))
    size(A) == size(B) == (m, m) || throw(DimensionMismatch("Expected $m by $m limits."))
    a = split_asymptotic_subspaces(A)
    b = A == B ? a : split_asymptotic_subspaces(B)
    u, s = a.k_unstable, b.k_stable
    u > 0 && s > 0 && u + s == m &&
        (ku === nothing || ku == u) && (ks === nothing || ks == s) ||
        throw(MaslovEvansError(:evans_function, :inconsistent_splitting,
            "The $u left and $s right modes do not give the required split in dimension $m."))
    U = left_init === nothing ? a.U_basis : Matrix{typeof(λ)}(left_init)
    S = right_init === nothing ? b.S_basis : Matrix{typeof(λ)}(right_init)
    size(U) == (m, u) && size(S) == (m, s) ||
        throw(DimensionMismatch("Expected initial frames of sizes ($m, $u) and ($m, $s)."))
    normalize = A == B && left_init === nothing && right_init === nothing
    return U, S, a, b, normalize
end

# A positive diagonal retains complex orientation in Q. Scale each column
# before the Householder steps for frames of widely different magnitudes.
function _ev_qr(W)
    T = real(eltype(W))
    logvol = zero(T)
    V = copy(W)
    for v in eachcol(V)
        scale = maximum(abs, v)
        isfinite(scale) && scale > 0 || throw(MaslovEvansError(:evans_function,
            :rank_deficient, "A frame column vanished or became nonfinite."))
        v ./= scale
        logvol += log(scale)
    end
    Q, R = generic_qr(V; positive_diag = true)
    for i in axes(R, 1)
        d = abs(R[i, i])
        d > eps(T) * size(W, 1) || throw(MaslovEvansError(:evans_function,
            :rank_deficient, "A frame lost numerical rank. Check the initial data or refine the mesh."))
        logvol += log(d)
    end
    return Q, logvol
end

# The positive scale is returned separately only outside the safe exponent
# range. The phase always stays in value, including during contour sampling.
function _ev_result(z::Complex{T}, d, g, method, u, s, orth, symp) where {T}
    isfinite(d) && isfinite(g) || throw(MaslovEvansError(method, :nonfinite,
        "Shooting produced a nonfinite determinant. Refine the spatial mesh."))
    value, scale = zero(z), zero(z)
    if !iszero(d)
        mag = abs(d)
        logmag = log(mag) + real(g)
        phase = (d / mag) * cis(imag(g))
        if log(floatmin(T)) + 1 < logmag < log(floatmax(T)) - 1
            value = phase * exp(logmag)
        else
            value, scale = phase, complex(logmag)
        end
    end
    return EvansEvaluation(z, value, scale, method, u, s, orth, symp,
                           isfinite(value) && isfinite(orth) && isfinite(symp))
end

# A positive elapsed coordinate keeps the damping attractive at both ends.
# The spatial origin is restored explicitly at every Runge–Kutta stage.
function _ev_march!(rhs!, y, start::T, stop, steps, integrator; callback = nothing) where {T}
    start == stop && return y
    direction = sign(stop - start)
    rate! = (dy, v, t) -> rhs!(dy, v, start + direction * T(t), direction)
    return _integrate_spatial_fixed!(y, rate!, zero(T), abs(stop - start), steps;
                                     integrator, callback)
end

function _ev_mesh(λ, L, steps, match_x, integrator)
    T = _real_scalar_type(λ)
    limit, x = T(L), T(match_x)
    isfinite(λ) && isfinite(limit) && limit > 0 && abs(x) <= limit ||
        throw(ArgumentError("Use a finite spectral parameter, positive L and |match_x| ⩽ L."))
    steps isa Integer && steps > 0 || throw(ArgumentError("The step count must be positive."))
    integrator in (:rk4, :midpoint, :dp54) ||
        throw(ArgumentError("Choose :rk4, :midpoint or :dp54."))
    return Complex{T}(λ), limit, Int(steps), x
end

# The logarithm of det(H) in the thin polar decomposition is also the
# logarithm of the QR volume. Newton iteration gives the unitary part of
# the small triangular factor, so the resulting frame is the polar factor.
function _ev_polar(W)
    Q, logvol = _ev_qr(W)
    size(W, 2) == 1 && return Q, logvol
    T = real(eltype(W))
    X = Q' * W
    for _ in 1:32
        Y = inv(X')
        a = sqrt(norm(Y) / norm(X))
        X = (a * X + Y / a) / 2
        norm(X' * X - I) <= 16size(X, 1) * eps(T) && return Q * X, logvol
    end
    throw(MaslovEvansError(:evans_continuous_orth, :polar_iteration,
        "Polar projection failed. Refine the spatial mesh."))
end

# In exact arithmetic the symplectic midpoint map preserves isotropy.
# Remove any roundoff component along J conj(q) as well as along q.
function _ev_symplectic_qr(W)
    Q, logvol = _ev_qr(W)
    defect = norm(symplectic_pairing_matrix(Q, Q))
    n = size(Q, 2)
    for j in 2:n
        v = view(Q, :, j)
        for i in 1:(j-1)
            q = view(Q, :, i)
            v .-= dot(q, v) .* q
            b = symplectic_form(q, v)
            for l in 1:n
                v[l] -= b * conj(q[n+l])
                v[n+l] += b * conj(q[l])
            end
        end
        r = norm(v)
        r > eps(real(eltype(W))) || throw(MaslovEvansError(:evans_symplectic,
            :isotropy_loss, "The frame lost rank under symplectic projection."))
        v ./= r
        logvol += log(r)
    end
    return Q, logvol, defect
end

# The determinant of a numerical step restricted to the limiting subspace
# is the product of its scalar amplification factors, even for a Jordan
# block. Measure them once, with the same stepper, to cancel the accumulated
# phase and amplitude error in the tails of a long shooting interval.
function _ev_limit_step(μ, h, integrator)
    iszero(h) && return zero(eltype(μ))
    factors = ones(eltype(μ), length(μ))
    rate! = (dv, v, t) -> (dv .= μ .* v)
    _integrate_spatial_fixed!(factors, rate!, zero(h), h, 1; integrator)
    return sum(log, factors)
end

# A midpoint step acts on the Hamiltonian generator itself. Removing a
# scalar shift inside this step would spoil its symplectic property.
function _ev_projected_leg(sys, z, W, μ, start, stop, steps, integrator, polar)
    Q, g = _ev_qr(W)
    defect = Ref(zero(real(z)))
    scale = Ref(complex(g))
    shift = polar ? sum(μ) / size(W, 2) : zero(z)
    growth = _ev_limit_step(μ .- shift, (stop-start)/steps, integrator)
    function project!(j, t, Y)
        iszero(j) && return
        if polar
            U, h = _ev_polar(Y)
        else
            U, h, d = _ev_symplectic_qr(Y)
            defect[] = max(defect[], d)
        end
        scale[] += h - growth
        copyto!(Y, U)
        return nothing
    end
    function rate!(dY, Y, x, direction)
        mul!(dY, _ev_matrix(sys, x, z), Y)
        @. dY = direction * (dY - shift * Y)
        return nothing
    end
    _ev_march!(rate!, Q, start, stop, steps, integrator; callback = project!)
    return Q, scale[], defect[]
end

function _ev_continuous_leg(sys, z, W, μ, start, stop, steps, integrator, variant, damping)
    variant === :polar &&
        return _ev_projected_leg(sys, z, W, μ, start, stop, steps, integrator, true)
    σ = sum(μ)
    Q, g = _ev_qr(W)
    y = vcat(vec(Q), complex(g))
    m, k = size(Q)
    function rate!(dy, y, x, direction)
        Ω = reshape(view(y, 1:m*k), m, k)
        dΩ = reshape(view(dy, 1:m*k), m, k)
        A = _ev_matrix(sys, x, z)
        mul!(dΩ, A, Ω)
        B = Ω' * dΩ
        if variant !== :drury || !iszero(damping)
            G = Ω' * Ω
            variant === :davey && (B = G \ B)
            E = Ω * (I - G)
            variant === :bridges_reich && (dΩ .-= A' * E)
            dΩ .+= (direction * damping) .* E
        end
        dΩ .= direction .* (dΩ .- Ω * B)
        # Equation (31) subtracts the trace on the *limiting* plane.
        # Projecting the far-field matrix on the moving plane changes D.
        dy[end] = direction * (tr(B) - σ)
        return nothing
    end
    _ev_march!(rate!, y, start, stop, steps, integrator)
    copyto!(Q, 1, y, 1, m*k)
    return Q, y[end], zero(real(z))
end

function _ev_compound_leg(sys, z, W, σ, start, stop, steps, integrator)
    Q, g = _ev_qr(W)
    plan = compound_plan(size(W)...)
    w = frame_to_wedge(Q)
    volume = Ref(g)
    function rescale!(j, t, v)
        iszero(j) && return
        r = maximum(abs, v)
        isfinite(r) && r > 0 || throw(MaslovEvansError(:evans_compound, :lost_volume,
            "The compound solution vanished or overflowed. Refine the spatial mesh."))
        if r > 16 || 16r < 1
            v ./= r
            volume[] += log(r)
        end
        return nothing
    end
    function rate!(dv, v, x, direction)
        compound_action!(dv, plan, _ev_matrix(sys, x, z), v)
        @. dv = direction * (dv - σ * v)
        return nothing
    end
    _ev_march!(rate!, w, start, stop, steps, integrator; callback = rescale!)
    return w, volume[]
end

"""
    evans_continuous_orth(sys, lambda; L = 12.0, steps = 400, variant = :drury,
        damping = 0.0, integrator = :rk4, left_init = nothing,
        right_init = nothing, match_x = 0.0) -> EvansEvaluation

Shoot the growing frame from `−L` and the decaying frame from `L` to
`match_x`. The choices `:drury`, `:davey` and `:bridges_reich` evolve the
frame and logarithmic determinant together. Nonnegative damping attracts
each frame to the Stiefel manifold in its direction of integration. The
`:polar` variant projects the centered linear solution after each step.
See [Humpherys and Zumbrun (2006)](@cite:Humpherys2006a), equations
(10)–(13), (20), (24)–(31) and Remark 8, and
[Ledoux et al. (2010)](@cite:Ledoux2010), Section 4.3.

The radial rate subtracts the fixed asymptotic trace as in equation (31).
The matching determinant orders the unstable columns first. Equal end
matrices give unit far-field normalization unless either frame is supplied.
The `steps` on each side use `:rk4`, `:dp54` or `:midpoint`.
See [`evans_function`](@ref) for the scale convention.

```jldoctest
julia> using MaslovEvans

julia> sys = GeneralSpatialSystem(2, (x, z) -> [1 z; 0 -1]);

julia> evans_continuous_orth(sys, 0.2; steps = 12).value ≈ 1
true
```
"""
function evans_continuous_orth(sys::AbstractSpatialSystem, lambda::Number;
                               L = 12.0, steps = 400, variant = :drury, damping = 0.0,
                               integrator = :rk4, left_init = nothing, right_init = nothing,
                               match_x = 0.0)
    z, l, n, x = _ev_mesh(lambda, L, steps, match_x, integrator)
    variant in (:drury, :davey, :bridges_reich, :polar) ||
        throw(ArgumentError("Choose :drury, :davey, :bridges_reich or :polar."))
    c = typeof(l)(damping)
    isfinite(c) && c >= 0 || throw(ArgumentError("Damping must be finite and nonnegative."))
    U, S, a, b, normalize = _ev_endpoints(sys, z, left_init, right_init)
    V, gu, _ = _ev_continuous_leg(sys, z, U, a.unstable_values, -l, x, n, integrator, variant, c)
    W, gs, _ = _ev_continuous_leg(sys, z, S, b.stable_values, l, x, n, integrator, variant, c)
    d = generic_det(hcat(V, W))
    normalize && (d /= generic_det(hcat(U, S)))
    orth = max(orthogonality_defect(V), orthogonality_defect(W))
    symp = sys isa HamiltonianSpatialSystem ?
        max(lagrangian_defect(V), lagrangian_defect(W)) : zero(l)
    return _ev_result(z, d, gu + gs, :continuous_orth, size(U, 2), size(S, 2), orth, symp)
end

"""
    evans_compound(sys, lambda; L = 12.0, steps = 400, integrator = :rk4,
        left_init = nothing, right_init = nothing, match_x = 0.0) -> EvansEvaluation

Integrate the two additive compounds after subtracting their far-field
growth rates. The returned pairing is the coefficient of `S ∧ U` in
standard volume, following [Chardard (2009)](@cite:Chardard2009a),
Section 3.6, equations (3.6.21)–(3.6.25). Without initial frames, equal
limits give unit far-field pairing. Supplied frames retain their full
scale and the stable columns precede the unstable ones. Swapping those
groups multiplies the answer by `(−1)^(k_stable k_unstable)`.

```jldoctest
julia> using MaslovEvans

julia> sys = GeneralSpatialSystem(2, (x, z) -> [1 z; 0 -1]);

julia> evans_compound(sys, 0.2im; steps = 10).value ≈ 1
true
```
"""
function evans_compound(sys::AbstractSpatialSystem, lambda::Number; L = 12.0, steps = 400,
                        integrator = :rk4, left_init = nothing, right_init = nothing,
                        match_x = 0.0)
    z, l, n, x = _ev_mesh(lambda, L, steps, match_x, integrator)
    U, S, a, b, normalize = _ev_endpoints(sys, z, left_init, right_init)
    m, k = size(U)
    u, gu = _ev_compound_leg(sys, z, U, a.sigma_unstable, -l, x, n, integrator)
    s, gs = _ev_compound_leg(sys, z, S, b.sigma_stable, l, x, n, integrator)
    d = wedge_pairing(s, u, m, k)
    normalize && (d /= wedge_pairing(frame_to_wedge(S), frame_to_wedge(U), m, k))
    return _ev_result(z, d, gu + gs, :compound, k, m-k, zero(l), zero(l))
end

"""
    evans_symplectic(sys::HamiltonianSpatialSystem, lambda; L = 12.0,
        steps = 400, integrator = :midpoint, left_init = nothing,
        right_init = nothing, match_x = 0.0) -> EvansEvaluation

Compute the determinant of the bilinear symplectic pairings of left and
right solutions, as in [Chardard and Bridges (2015)](@cite:Chardard2015),
Section 8.1, equation (8.8). The same formula extends to complex symmetric
pencils by using the transpose in the pairing and the adjoint only for QR.
The implicit midpoint rule preserves isotropy in exact arithmetic.
The reported `symplectic_defect` measures the largest defect before
correction. Each QR volume is divided by the determinant of the same
numerical step on the limiting plane in logarithmic coordinates. Equal limits
give unit far-field normalization unless initial frames are supplied.

```jldoctest
julia> using MaslovEvans

julia> sys = HamiltonianSpatialSystem(1, (x, z) -> [-1.0 0; 0 1]);

julia> evans_symplectic(sys, 0.0; L = 2, steps = 40).symplectic_defect < 1e-12
true
```
"""
function evans_symplectic(sys::HamiltonianSpatialSystem, lambda::Number;
                          L = 12.0, steps = 400, integrator = :midpoint,
                          left_init = nothing, right_init = nothing, match_x = 0.0)
    z, l, n, x = _ev_mesh(lambda, L, steps, match_x, integrator)
    U, S, a, b, normalize = _ev_endpoints(sys, z, left_init, right_init)
    V, gu, du = _ev_projected_leg(sys, z, U, a.unstable_values, -l, x, n, integrator, false)
    W, gs, ds = _ev_projected_leg(sys, z, S, b.stable_values, l, x, n, integrator, false)
    d = generic_det(symplectic_pairing_matrix(V, W))
    normalize && (d /= generic_det(symplectic_pairing_matrix(U, S)))
    orth = max(orthogonality_defect(V), orthogonality_defect(W))
    return _ev_result(z, d, gu + gs, :symplectic, sys.n, sys.n, orth, max(du, ds))
end

"""
    evans_function(sys, lambda; method = :auto, kwargs...) -> EvansEvaluation

Evaluate the Evans determinant outside the essential spectrum. The default
uses [`evans_symplectic`](@ref) for Hamiltonian systems and
[`evans_continuous_orth`](@ref) for general systems. Explicit choices are
`:symplectic`, `:continuous_orth` and `:compound`. The endpoints must have
complementary dimensions and `−L ⩽ match_x ⩽ L`.

The determinant is `value * exp(log_scale)`. The scale is zero in the
ordinary exponent range. Otherwise `value` carries the phase and the real
`log_scale` carries the log modulus. For a wave connecting different end
states use [`kato_track_subspace`](@ref) for coherent phases across samples.

```jldoctest
julia> using MaslovEvans

julia> sys = GeneralSpatialSystem(2, (x, z) -> [1 z; 0 -1]);

julia> evans_function(sys, 0.2; steps = 12).method
:continuous_orth
```
"""
function evans_function(sys::AbstractSpatialSystem, lambda::Number; method = :auto, kwargs...)
    if method === :auto
        method = sys isa HamiltonianSpatialSystem ? :symplectic : :continuous_orth
    end
    method === :continuous_orth && return evans_continuous_orth(sys, lambda; kwargs...)
    method === :compound && return evans_compound(sys, lambda; kwargs...)
    method === :symplectic && sys isa HamiltonianSpatialSystem &&
        return evans_symplectic(sys, lambda; kwargs...)
    throw(ArgumentError("Unsupported Evans method $method for $(sys.name)."))
end

# All closed paths include the starting node exactly once more at the end.
_ev_contour_type(args...) = float(promote_type(map(x -> typeof(real(x)), args)...))

"""
    semicircle_contour(R; center = 0, n_arc = 64, n_imag = 32, shift = 0)

Trace the right semicircle counterclockwise from bottom to top and return
down its vertical diameter. The circle is centered at `center + shift`.
For imaginary `center` the contour lies in `Re λ ⩾ shift`. Choose a positive
shift to avoid continuous spectrum on the imaginary axis.

```jldoctest
julia> using MaslovEvans

julia> c = semicircle_contour(2f0; shift = 0.1f0);

julia> first(c) == last(c) && minimum(real, c) == 0.1f0
true
```
"""
function semicircle_contour(R::Real; center = zero(R), n_arc::Integer = 64,
                            n_imag::Integer = 32, shift::Real = zero(R))
    isfinite(R) && R > 0 && isfinite(center) && isfinite(shift) &&
        n_arc >= 2 && n_imag >= 1 ||
        throw(ArgumentError("Use a positive radius, finite center and shift, n_arc ⩾ 2 and n_imag ⩾ 1."))
    T = _ev_contour_type(R, center, shift)
    c, r = Complex{T}(center) + T(shift), T(R)
    path = Complex{T}[c + r * cispi(T(j)/n_arc - one(T)/2) for j in 0:n_arc]
    path[1], path[end] = c - im*r, c + im*r
    for j in 1:n_imag
        push!(path, c + im*r * (1 - T(2j)/n_imag))
    end
    path[end] = path[1]
    return path
end

"""
    rectangle_contour(re_min, re_max, im_min, im_max; n_per_side = 24)

Trace a closed rectangle counterclockwise from its lower left corner,
using `n_per_side` equal intervals along each edge.

```jldoctest
julia> using MaslovEvans

julia> rectangle_contour(0, 1, 0, 1; n_per_side = 1) == [0, 1, 1+im, im, 0]
true
```
"""
function rectangle_contour(re_min::Real, re_max::Real, im_min::Real, im_max::Real;
                           n_per_side::Integer = 24)
    re_min < re_max && im_min < im_max && n_per_side >= 1 &&
        all(isfinite, (re_min, re_max, im_min, im_max)) ||
        throw(ArgumentError("Use finite, strictly increasing bounds and a positive interval count."))
    T = _ev_contour_type(re_min, re_max, im_min, im_max)
    a, b, c, d = T(re_min), T(re_max), T(im_min), T(im_max)
    corners = (complex(a,c), complex(b,c), complex(b,d), complex(a,d), complex(a,c))
    path = Complex{T}[]
    for i in 1:4, j in 0:(n_per_side-1)
        push!(path, corners[i] + (T(j)/n_per_side) * (corners[i+1] - corners[i]))
    end
    return push!(path, first(path))
end

"""
    circle_contour(center, radius; n_points = 48)

Return `n_points` equally spaced nodes counterclockwise, starting at
`center + radius`, followed by an exact copy of the first node.

```jldoctest
julia> using MaslovEvans

julia> length(circle_contour(0, 1f0; n_points = 12))
13
```
"""
function circle_contour(center::Number, radius::Real; n_points::Integer = 48)
    isfinite(center) && isfinite(radius) && radius > 0 && n_points >= 3 ||
        throw(ArgumentError("Use a finite center, a positive radius and at least three points."))
    T = _ev_contour_type(center, radius)
    c, r = Complex{T}(center), T(radius)
    path = Complex{T}[c + r * cispi(T(2j)/n_points) for j in 0:(n_points-1)]
    return push!(path, first(path))
end

"""
    bromwich_contour(alpha, y_max; n_points = 64)

Sample the open line `alpha + i y` from `−y_max` to `y_max` inclusive.
A finite segment of the line used by [Chardard (2009)](@cite:Chardard2009a),
Section 3.6, requires a closing path for a winding count.

```jldoctest
julia> using MaslovEvans

julia> bromwich_contour(1, 2; n_points = 3) == [1-2im, 1, 1+2im]
true
```
"""
function bromwich_contour(alpha::Real, y_max::Real; n_points::Integer = 64)
    isfinite(alpha) && isfinite(y_max) && y_max > 0 && n_points >= 2 ||
        throw(ArgumentError("Use a finite abscissa, positive height and at least two points."))
    T = _ev_contour_type(alpha, y_max)
    return Complex{T}[complex(T(alpha), T(y_max) * (T(2j)/(n_points-1) - 1))
                      for j in 0:(n_points-1)]
end

function _ev_paths(sys, z)
    _, ku, ks = _ev_dims(sys)
    a = kato_track_subspace(t -> _ev_minus(sys, t), z; side = :unstable, k_expected = ku)
    b = kato_track_subspace(t -> _ev_plus(sys, t), z; side = :stable, k_expected = ks)
    return a.right_bases, b.right_bases
end

function _ev_samples(sys, z, method, kato, kwargs)
    if kato
        U, S = _ev_paths(sys, z)
        return [evans_function(sys, z[j]; method, left_init = U[j], right_init = S[j],
                               kwargs...) for j in eachindex(z)]
    end
    return [evans_function(sys, λ; method, kwargs...) for λ in z]
end

# A zero on the contour makes the argument undefined. Assign the largest
# possible jump to its two adjacent edges for refinement and diagnostics.
function _ev_jump(a::Complex{T}, b::Complex{T}) where {T}
    (iszero(a) || iszero(b)) && return T(π)
    return angle(conj(a / abs(a)) * (b / abs(b)))
end

"""
    evans_contour(sys, contour; method = :auto, kato = true, adaptive_refine = true,
        max_phase_jump = 0.35, max_refinements = 4, kwargs...) -> WindingResult

Count turns of the Evans image as in [Ledoux et al. (2010)](@cite:Ledoux2010),
Section 7.3. The argument principle counts zeros with multiplicity for a
positively oriented simple closed path enclosing a domain of analyticity.
The Kato frames are recomputed after each bisection pass. Set `kato = false`
only when the pointwise normalization is already coherent along the path.

The signed winding rounds the sum of principal phase changes divided by
`2π`. Reliability checks closure of both paths, separation from zero relative
to the largest sample and the maximum phase increment in radians. An open
path is always flagged. A finite mesh can miss turns between samples.
Compare against a finer starting path and spatial mesh before using the count.

```jldoctest
julia> using MaslovEvans

julia> sys = GeneralSpatialSystem(2, (x, z) -> [1 0; 0 -1]);

julia> w = evans_contour(sys, circle_contour(0, 1; n_points = 8); steps = 4);

julia> w.reliable && w.winding_number == 0
true
```
"""
function evans_contour(sys::AbstractSpatialSystem, contour::AbstractVector;
                       method = :auto, kato = true, adaptive_refine = true,
                       max_phase_jump = 0.35, max_refinements::Integer = 4, kwargs...)
    z = _ev_nodes(contour)
    T = real(eltype(z))
    limit = T(max_phase_jump)
    length(z) >= 2 || throw(ArgumentError("Supply at least two contour nodes."))
    zero(T) < limit < T(π) && max_refinements >= 0 ||
        throw(ArgumentError("Use a phase bound between zero and π and nonnegative refinements."))
    if kato && (haskey(kwargs, :left_init) || haskey(kwargs, :right_init))
        throw(ArgumentError("Set kato = false to specify your own initial frames."))
    end
    for pass in 0:max_refinements
        data = _ev_samples(sys, z, method, kato, kwargs)
        values = [d.value for d in data]
        jumps = [_ev_jump(values[i], values[i+1]) for i in 1:(length(z)-1)]
        largest = maximum(abs, jumps)
        if !adaptive_refine || largest <= limit || pass == max_refinements
            raw = sum(jumps) / (2T(π))
            turns = round(Int, raw)
            smallest = minimum(abs, values)
            biggest = maximum(abs, values)
            closed = length(z) >= 4 && first(z) == last(z) && any(!=(z[1]), z)
            coherent = abs(last(values) - first(values)) <=
                max(T(1)/1000, 256eps(T)) * abs(first(values))
            resolved = smallest > 64eps(T)*biggest && largest <= limit
            reliable = closed && coherent && resolved &&
                all(d -> d.converged && iszero(d.log_scale), data)
            return WindingResult(turns, raw, z, values, smallest, largest,
                                 pass, reliable, data[1].method)
        end
        next = eltype(z)[z[1]]
        for i in eachindex(jumps)
            abs(jumps[i]) > limit && push!(next, z[i] + (z[i+1] - z[i])/2)
            push!(next, z[i+1])
        end
        z = next
    end
end

# On a front there is no common far-field determinant to divide out.
# Continue from a fixed anchor so arbitrary Schur phases cannot enter
# the divided differences. Pulses already use a coherent normalization.
function _ev_root_sample(sys, z, anchor, method, kwargs)
    if !haskey(kwargs, :left_init) && !haskey(kwargs, :right_init) &&
            _ev_minus(sys, anchor) != _ev_plus(sys, anchor)
        U, S = _ev_paths(sys, [anchor, z])
        return evans_function(sys, z; method, left_init = last(U), right_init = last(S),
                              kwargs...)
    end
    return evans_function(sys, z; method, kwargs...)
end

# Deflate in logarithmic coordinates. A common positive scale cancels
# from both interpolation formulas and avoids overflowing a product.
function _ev_deflated(d, previous)
    r = abs(d.value)
    g = real(d.log_scale) + log(r)
    u = iszero(r) ? zero(d.value) : d.value / r
    for p in previous
        δ = d.lambda - p.root
        iszero(δ) && throw(MaslovEvansError(:evans_zeros, :deflation_pole,
            "An iterate landed on a deflated zero."))
        g -= p.multiplicity * log(abs(δ))
        u *= (conj(δ) / abs(δ))^p.multiplicity
    end
    return (; z = d.lambda, value = d.value, phase = u, logabs = g)
end

function _ev_increment(a, b, c, quadratic)
    offset = max(a.logabs, b.logabs, c.logabs)
    f = a.phase * exp(a.logabs - offset)
    g = b.phase * exp(b.logabs - offset)
    h = c.phase * exp(c.logabs - offset)
    v = c.z - b.z
    iszero(v) && return nothing
    slope = (h - g)/v
    if quadratic && a.z != b.z && a.z != c.z
        prev = (g - f)/(b.z - a.z)
        A = (slope - prev)/(c.z - a.z)
        B = slope + A*v
        disc = sqrt(B^2 - 4A*h)
        denom = abs(B + disc) >= abs(B - disc) ? B + disc : B - disc
        iszero(denom) || return -2h / denom
    end
    return iszero(slope) ? nothing : -h / slope
end

# For an isolated m-fold zero the modulus grows like radius^m.
# The geometric mean of opposite radii cancels the first smooth correction.
function _ev_multiplicity(sample, z::Complex{T}, tol) where {T}
    h = max(sqrt(sqrt(eps(T))), 8tol) * max(one(T), abs(z))
    function average(r)
        a, b = sample(z + r), sample(z - r)
        return (log(abs(a.value)) + real(a.log_scale) +
                log(abs(b.value)) + real(b.log_scale)) / 2
    end
    for r in (h, im*h)
        try
            p = (average(2r) - average(r)) / log(T(2))
            isfinite(p) && p >= one(T)/2 && return round(Int, p)
        catch e
            e isa MaslovEvansError && e.reason === :non_hyperbolic || rethrow()
        end
    end
    return 1
end

function _ev_polish(sample, seed::Complex{T}, previous, method, tol, maxiter) where {T}
    quadratic = method === :muller
    step = max(one(T), abs(seed))/100
    close_to_old(z) = any(p -> abs(z-p.root) <= 4tol * max(one(T), abs(p.root)), previous)
    function evaluate(z)
        while close_to_old(z)
            z += step
        end
        return _ev_deflated(sample(z), previous)
    end
    c = evaluate(seed)
    function result(p, j, ok)
        mult = ok ? _ev_multiplicity(sample, p.z, tol) : 0
        return EvansRootResult(p.z, p.value, mult, j, ok, method, T)
    end
    iszero(c.value) && return result(c, 0, true)
    maxiter == 0 && return result(c, 0, false)
    function nearby(h)
        try
            return evaluate(c.z + h)
        catch e
            e isa MaslovEvansError && e.reason === :non_hyperbolic || rethrow()
            return evaluate(c.z + im*h)
        end
    end
    b = nearby(step)
    a = quadratic ? nearby(2step) : b
    ref = max(a.logabs, b.logabs, c.logabs)
    for j in 1:maxiter
        Δ = _ev_increment(a, b, c, quadratic)
        (Δ === nothing || !isfinite(Δ) || close_to_old(c.z + Δ)) &&
            return result(c, j, false)
        next = evaluate(c.z + Δ)
        small = abs(Δ) <= tol * max(one(T), abs(next.z))
        reduced = next.logabs <= ref + log(sqrt(tol))
        if iszero(next.value) || (small && reduced)
            return result(next, j, true)
        end
        next.z == c.z && return result(next, j, false)
        a, b, c = b, c, next
    end
    return result(c, maxiter, false)
end

"""
    evans_zeros(sys, guesses; method = :muller, tol = nothing, maxiter = 40,
        deflate = true, evans_method = :auto, evans_kwargs...)

Polish one root per guess. Pass a number, a vector or a tuple of starting
values. The `:secant` option follows [Chardard (2009)](@cite:Chardard2009a),
Section 3.6. The `:muller` option uses Müller's quadratic interpolation
with the larger denominator as in [Hoffman (2001)](@cite:Hoffman2001),
Section 3.4.4. Complex roots can then be reached from real seeds.
Nearby starting values are generated automatically. Select the underlying
shooting method with `evans_method`.

The default step tolerance is `eps(T)^(2/3)`. The iteration also checks
residual reduction and optionally divides out previously converged roots.
The multiplicity estimate compares the modulus at two radii around the
zero and assumes it is isolated. A failed search has multiplicity zero.
The residual describes the discretized determinant. Check the roots again
after increasing `L` and `steps` to control truncation and integration errors.

```jldoctest
julia> using MaslovEvans

julia> sys = poschl_teller_system(1);

julia> r = only(evans_zeros(sys, 0.05; evans_method = :compound, steps = 300));

julia> r.converged && abs(r.root) < 1e-5
true
```
"""
function evans_zeros(sys::AbstractSpatialSystem, guesses; method = :muller,
                     tol = nothing, maxiter::Integer = 40, deflate = true,
                     evans_method = :auto, evans_kwargs...)
    method in (:secant, :muller) || throw(ArgumentError("Choose :secant or :muller."))
    maxiter >= 0 || throw(ArgumentError("The iteration limit must be nonnegative."))
    seeds = guesses isa Number ? [guesses] : collect(guesses)
    isempty(seeds) && return EvansRootResult[]
    z = _ev_nodes(seeds)
    T = real(eltype(z))
    target = tol === nothing ? eps(T)^(T(2)/3) : T(tol)
    zero(T) < target < one(T) || throw(ArgumentError("Use a tolerance strictly between zero and one."))
    results, previous = EvansRootResult{T}[], EvansRootResult{T}[]
    for seed in z
        sample = λ -> _ev_root_sample(sys, λ, seed, evans_method, evans_kwargs)
        r = _ev_polish(sample, seed, previous, method, target, maxiter)
        push!(results, r)
        deflate && r.converged && push!(previous, r)
    end
    return results
end
