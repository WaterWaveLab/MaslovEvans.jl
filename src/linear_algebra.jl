# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Generic-precision (Float32, Float64, Double64, BigFloat) symplectic linear algebra,
# Schur/eigen decomposition, Sylvester spectral projectors, asymptotic subspace splitting,
# and WaveTimeSteppers-backed ODE integration helpers.

@inline _real_scalar_type(::Type{T}) where {T<:AbstractFloat} = T
@inline _real_scalar_type(::Type{Complex{T}}) where {T<:AbstractFloat} = T
@inline _real_scalar_type(::Type{T}) where {T<:Real} = Float64
@inline _real_scalar_type(::Type{Complex{T}}) where {T<:Real} = Float64
@inline _real_scalar_type(x::Number) = _real_scalar_type(typeof(x))

"""
    canonical_J(n::Integer, ::Type{T} = Float64) -> Matrix{T}

Return the canonical `2n × 2n` skew-symmetric symplectic structure matrix

```text
J = [  0   −I_n ]
    [ I_n    0  ]
```

following [Chardard et al. (2011)](@cite:Chardard2011a), equation (1.2), and
[Chardard and Bridges (2015)](@cite:Chardard2015), equation (2.2). Note that
`Jᵀ = −J`, `J² = −I`, and `J⁻¹ = −J`.

```jldoctest
julia> using MaslovEvans

julia> canonical_J(1) == [0.0 -1.0; 1.0 0.0]
true
```
"""
function canonical_J(n::Integer, ::Type{T} = Float64) where {T<:Number}
    n_i = Int(n)
    n_i >= 1 || throw(ArgumentError("Half-dimension n must be positive (got $n_i)."))
    J = zeros(T, 2n_i, 2n_i)
    @inbounds for i in 1:n_i
        J[i, n_i + i] = -one(T)
        J[n_i + i, i] = one(T)
    end
    return J
end

"""
    symplectic_form(u::AbstractVector, v::AbstractVector)

Evaluate the canonical bilinear symplectic 2-form `Ω(u, v) = uᵀ J v` on `ℝ^{2n}`
(or `ℂ^{2n}` without conjugation), equal to `∑_{j=1}^n (u_{n+j} v_j − u_j v_{n+j})`,
matching [Chardard and Bridges (2015)](@cite:Chardard2015), Section 7.

```jldoctest
julia> using MaslovEvans

julia> symplectic_form([1.0, 0.0], [0.0, 1.0])
-1.0
```
"""
function symplectic_form(u::AbstractVector, v::AbstractVector)
    m = length(u)
    m == length(v) && iseven(m) && m >= 2 ||
        throw(DimensionMismatch("symplectic_form requires equal even-length vectors (got $(length(u)) and $(length(v)))."))
    n = m ÷ 2
    T = promote_type(eltype(u), eltype(v))
    acc = zero(T)
    @inbounds for j in 1:n
        acc += u[n + j] * v[j] - u[j] * v[n + j]
    end
    return acc
end

"""
    symplectic_pairing_matrix(U::AbstractMatrix, V::AbstractMatrix)

Return the matrix `M` with entries `M[i, j] = Ω(U[:, i], V[:, j]) = (Uᵀ J V)[i, j]`
for two frames `U ∈ ℂ^{2n × k₁}` and `V ∈ ℂ^{2n × k₂}`.

```jldoctest
julia> using MaslovEvans

julia> symplectic_pairing_matrix([1.0; 0.0;;], [0.0; 1.0;;]) == [-1.0;;]
true
```
"""
function symplectic_pairing_matrix(U::AbstractMatrix, V::AbstractMatrix)
    m = size(U, 1)
    size(V, 1) == m && iseven(m) && m >= 2 ||
        throw(DimensionMismatch("Frames must share an even number of rows (got $(size(U)) and $(size(V)))."))
    n = m ÷ 2
    k1, k2 = size(U, 2), size(V, 2)
    T = promote_type(eltype(U), eltype(V))
    M = Matrix{T}(undef, k1, k2)
    @inbounds for j in 1:k2, i in 1:k1
        acc = zero(T)
        for l in 1:n
            acc += U[n + l, i] * V[l, j] - U[l, i] * V[n + l, j]
        end
        M[i, j] = acc
    end
    return M
end

# Evaluate Hamiltonian generator B(x, λ) = J⁻¹ C(x, λ) = [0 I; -I 0] C(x, λ)
function hamiltonian_B(sys::HamiltonianSpatialSystem, x, λ)
    if sys.B !== nothing
        return sys.B(x, λ)
    end
    C = sys.C(x, λ)
    return _Jinv_mul(C, sys.n)
end

function hamiltonian_B_minus(sys::HamiltonianSpatialSystem, λ)
    C = sys.C_minus(λ)
    return _Jinv_mul(C, sys.n)
end

function hamiltonian_B_plus(sys::HamiltonianSpatialSystem, λ)
    C = sys.C_plus(λ)
    return _Jinv_mul(C, sys.n)
end

@inline function _Jinv_mul(C::AbstractMatrix, n::Int)
    T = eltype(C)
    B = Matrix{T}(undef, 2n, 2n)
    @inbounds for j in 1:2n, i in 1:n
        B[i, j] = C[n + i, j]
        B[n + i, j] = -C[i, j]
    end
    return B
end

# --- Generic-precision QR, determinant, and spectral norm ---

"""
    generic_qr(A::AbstractMatrix; positive_diag::Bool = false) -> (Q, R)

Compute an economy QR factorization `A = Q * R` (`Q` with orthonormal columns,
`R` upper triangular) using Householder reflections in any floating-point
precision (`Float32`, `Float64`, `Double64`, `BigFloat`, real or complex).
When `positive_diag = true`, column phases are scaled so real diagonal entries
of `R` are non-negative.

```jldoctest
julia> using MaslovEvans, LinearAlgebra

julia> Q, R = generic_qr([1.0 1.0; 1.0 -1.0; 0.0 1.0]);

julia> norm(Q' * Q - I) < 1e-14 && norm(Q * R - [1.0 1.0; 1.0 -1.0; 0.0 1.0]) < 1e-14
true
```
"""
function generic_qr(A::AbstractMatrix{S}; positive_diag::Bool = false) where {S<:Number}
    m, k = size(A)
    k <= m || throw(DimensionMismatch("Economy QR requires rows >= columns (got $(size(A)))."))
    T = S <: AbstractFloat || S <: Complex{<:AbstractFloat} ? S : float(S)
    R_full = Matrix{T}(A)
    Q = zeros(T, m, k)
    @inbounds for i in 1:k
        Q[i, i] = one(T)
    end
    # Store Householder reflectors to apply backward to Q
    vs = Vector{Vector{T}}(undef, k)
    taus = Vector{real(T)}(undef, k)
    @inbounds for j in 1:k
        x = R_full[j:m, j]
        nx = norm(x)
        if iszero(nx)
            vs[j] = zeros(T, m - j + 1)
            taus[j] = zero(real(T))
            continue
        end
        alpha = x[1]
        if T <: Real
            sigma = alpha >= zero(T) ? nx : -nx
        else
            na = abs(alpha)
            sigma = iszero(na) ? T(nx) : (alpha / na) * nx
        end
        v = copy(x)
        v[1] += sigma
        nv2 = real(dot(v, v))
        tau = iszero(nv2) ? zero(real(T)) : real(T)(2) / nv2
        vs[j] = v
        taus[j] = tau
        # Apply H_j = I - tau v vᴴ to R_full[j:m, j:k]
        for col in j:k
            acc = zero(T)
            for idx in 1:length(v)
                acc += conj(v[idx]) * R_full[j + idx - 1, col]
            end
            acc *= tau
            for idx in 1:length(v)
                R_full[j + idx - 1, col] -= v[idx] * acc
            end
        end
        R_full[j, j] = -sigma
        for row in (j + 1):m
            R_full[row, j] = zero(T)
        end
    end
    # Accumulate Q = H_1 H_2 ... H_k [I_k; 0]
    @inbounds for j in k:-1:1
        tau = taus[j]
        iszero(tau) && continue
        v = vs[j]
        for col in j:k
            acc = zero(T)
            for idx in 1:length(v)
                acc += conj(v[idx]) * Q[j + idx - 1, col]
            end
            acc *= tau
            for idx in 1:length(v)
                Q[j + idx - 1, col] -= v[idx] * acc
            end
        end
    end
    R = Matrix{T}(R_full[1:k, 1:k])
    @inbounds for j in 1:k, i in (j + 1):k
        R[i, j] = zero(T)
    end
    if positive_diag
        @inbounds for j in 1:k
            d = R[j, j]
            ad = abs(d)
            if ad > zero(real(T))
                ph = T <: Real ? (d < zero(T) ? -one(T) : one(T)) : (d / ad)
                Q[:, j] .*= ph
                for col in j:k
                    R[j, col] /= ph
                end
            end
        end
    end
    return Q, R
end

"""
    generic_det(A::AbstractMatrix)

Compute the exact determinant of a square matrix in any floating-point
precision (`Float32`, `Float64`, `Double64`, `BigFloat`, real or complex) using
partial-pivoting LU factorization.

```jldoctest
julia> using MaslovEvans

julia> generic_det([2.0 1.0; 3.0 4.0]) ≈ 5.0
true
```
"""
function generic_det(A::AbstractMatrix{S}) where {S<:Number}
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch("Determinant requires a square matrix (got $(size(A)))."))
    T = S <: AbstractFloat || S <: Complex{<:AbstractFloat} ? S : float(S)
    n == 0 && return one(T)
    n == 1 && return T(A[1, 1])
    n == 2 && return T(A[1, 1]) * T(A[2, 2]) - T(A[1, 2]) * T(A[2, 1])
    M = Matrix{T}(A)
    sign_p = one(T)
    @inbounds for k in 1:n
        piv = k
        best = abs(M[k, k])
        for i in (k + 1):n
            v = abs(M[i, k])
            if v > best
                best = v
                piv = i
            end
        end
        iszero(best) && return zero(T)
        if piv != k
            sign_p = -sign_p
            for j in k:n
                M[k, j], M[piv, j] = M[piv, j], M[k, j]
            end
        end
        inv_piv = inv(M[k, k])
        for i in (k + 1):n
            f = M[i, k] * inv_piv
            for j in (k + 1):n
                M[i, j] -= f * M[k, j]
            end
        end
    end
    acc = sign_p
    @inbounds for k in 1:n
        acc *= M[k, k]
    end
    return acc
end

"""
    generic_opnorm(A::AbstractMatrix)

Compute the induced spectral 2-norm `‖A‖₂` in any floating-point precision
(`Float32`, `Float64`, `Double64`, `BigFloat`, real or complex).

```jldoctest
julia> using MaslovEvans

julia> generic_opnorm([3.0 0.0; 0.0 -4.0]) ≈ 4.0
true
```
"""
function generic_opnorm(A::AbstractMatrix{S}) where {S<:Number}
    T = _real_scalar_type(S)
    isempty(A) && return zero(T)
    if T === Float32 || T === Float64
        return T(opnorm(A, 2))
    end
    # Exact 2-norm via largest eigenvalue of Aᴴ A (or A Aᴴ, whichever is smaller)
    m, n = size(A)
    G = m >= n ? (Matrix(A)' * Matrix(A)) : (Matrix(A) * Matrix(A)')
    _, _, vals = generic_schur(G)
    lam_max = maximum(z -> max(zero(T), real(z)), vals; init = zero(T))
    return sqrt(lam_max)
end

"""
    orthogonality_defect(Q::AbstractMatrix)

Return the spectral 2-norm `‖Qᴴ Q − I‖₂` measuring departure from column
orthonormality on the Stiefel manifold.

```jldoctest
julia> using MaslovEvans

julia> orthogonality_defect([1.0 0.0; 0.0 1.0; 0.0 0.0]) < 1e-15
true
```
"""
function orthogonality_defect(Q::AbstractMatrix{S}) where {S<:Number}
    k = size(Q, 2)
    T = _real_scalar_type(S)
    k == 0 && return zero(T)
    G = Q' * Q
    @inbounds for i in 1:k
        G[i, i] -= one(eltype(G))
    end
    return generic_opnorm(G)
end

"""
    lagrangian_defect(Q::AbstractMatrix)

Return the symplectic isotropy defect `α(Q) = ρ(Qᵀ J Q) = ‖Qᵀ J Q‖₂` for an
orthonormal frame `Q ∈ ℝ^{2n × n}` (or `‖Qᵀ J Q‖₂ / max(‖Q‖₂², 1)` for a
general frame), following [Chardard et al. (2011)](@cite:Chardard2011a),
Section 9.

```jldoctest
julia> using MaslovEvans

julia> lagrangian_defect([1.0; 0.0;;]) == 0.0
true
```
"""
function lagrangian_defect(Q::AbstractMatrix{S}) where {S<:Number}
    m = size(Q, 1)
    iseven(m) || throw(DimensionMismatch("Lagrangian frame must have an even number of rows (got $m)."))
    T = _real_scalar_type(S)
    P = symplectic_pairing_matrix(Q, Q)
    scale = max(generic_opnorm(Q)^2, one(T))
    return generic_opnorm(P) / scale
end

# --- Generic-precision complex Schur and eigensolver ---

function _givens_c(a::Complex{T}, b::Complex{T}) where {T<:AbstractFloat}
    if iszero(b)
        return one(T), zero(Complex{T}), a
    elseif iszero(a)
        nb = abs(b)
        return zero(T), conj(b) / nb, Complex{T}(nb, zero(T))
    end
    scale = max(abs(a), abs(b))
    ar, br = a / scale, b / scale
    nr = hypot(abs(ar), abs(br))
    c = abs(ar) / nr
    ph = ar / abs(ar)
    s = ph * conj(br) / nr
    return c, s, scale * ph * nr
end

function _apply_givens_l!(A::Matrix{Complex{T}}, i::Int, j::Int, c::T, s::Complex{T}, c1::Int, c2::Int) where {T<:AbstractFloat}
    cs = conj(s)
    @inbounds for k in c1:c2
        ai, aj = A[i, k], A[j, k]
        A[i, k] = c * ai + s * aj
        A[j, k] = -cs * ai + c * aj
    end
    return A
end

function _apply_givens_r!(A::Matrix{Complex{T}}, i::Int, j::Int, c::T, s::Complex{T}, r1::Int, r2::Int) where {T<:AbstractFloat}
    cs = conj(s)
    @inbounds for k in r1:r2
        ai, aj = A[k, i], A[k, j]
        A[k, i] = c * ai + cs * aj
        A[k, j] = -s * ai + c * aj
    end
    return A
end

function _hessenberg_c(A::Matrix{Complex{T}}) where {T<:AbstractFloat}
    n = size(A, 1)
    H = copy(A)
    Q = Matrix{Complex{T}}(I, n, n)
    n <= 2 && return H, Q
    @inbounds for k in 1:(n - 2)
        x = H[(k + 1):n, k]
        nx = norm(x)
        iszero(nx) && continue
        alpha = x[1]
        na = abs(alpha)
        sigma = iszero(na) ? Complex{T}(nx, zero(T)) : (alpha / na) * nx
        v = copy(x)
        v[1] += sigma
        nv2 = real(dot(v, v))
        iszero(nv2) && continue
        tau = T(2) / nv2
        for j in k:n
            acc = zero(Complex{T})
            for i in 1:length(v)
                acc += conj(v[i]) * H[k + i, j]
            end
            acc *= tau
            for i in 1:length(v)
                H[k + i, j] -= v[i] * acc
            end
        end
        H[k + 1, k] = -sigma
        for i in (k + 2):n
            H[i, k] = zero(Complex{T})
        end
        for i in 1:n
            acc = zero(Complex{T})
            for j in 1:length(v)
                acc += H[i, k + j] * v[j]
            end
            acc *= tau
            for j in 1:length(v)
                H[i, k + j] -= acc * conj(v[j])
            end
        end
        for i in 1:n
            acc = zero(Complex{T})
            for j in 1:length(v)
                acc += Q[i, k + j] * v[j]
            end
            acc *= tau
            for j in 1:length(v)
                Q[i, k + j] -= acc * conj(v[j])
            end
        end
    end
    return H, Q
end

function _wilkinson_2x2(a::Complex{T}, b::Complex{T}, c::Complex{T}, d::Complex{T}) where {T<:AbstractFloat}
    tr2 = a + d
    df = a - d
    disc = sqrt(df * df + T(4) * b * c)
    l1 = (tr2 + disc) / T(2)
    l2 = (tr2 - disc) / T(2)
    return abs(l1 - d) <= abs(l2 - d) ? l1 : l2
end

"""
    generic_schur(A::AbstractMatrix; max_sweeps = 100) -> (S, Q, values)

Compute the complex Schur decomposition `A = Q * S * Qᴴ` (`S` upper triangular,
`Q` unitary) in arbitrary floating-point precision (`Float32`, `Float64`,
`Double64`, or `BigFloat`).

```jldoctest
julia> using MaslovEvans, LinearAlgebra

julia> S, Q, vals = generic_schur([0.0 -1.0; 1.0 0.0]);

julia> norm(Q * S * Q' - [0.0 -1.0; 1.0 0.0]) < 1e-14
true
```
"""
function generic_schur(A::AbstractMatrix{S}; max_sweeps::Integer = 100) where {S<:Number}
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch("generic_schur requires a square matrix (got $(size(A)))."))
    T = _real_scalar_type(S)
    Ac = Matrix{Complex{T}}(A)
    n == 0 && return Ac, Matrix{Complex{T}}(I, 0, 0), Complex{T}[]
    n == 1 && return Ac, Matrix{Complex{T}}(I, 1, 1), Complex{T}[Ac[1, 1]]
    if T === Float32 || T === Float64
        F = schur(Ac)
        return Matrix{Complex{T}}(F.T), Matrix{Complex{T}}(F.Z), Vector{Complex{T}}(F.values)
    end
    H, Q = _hessenberg_c(Ac)
    tol = eps(T)
    max_iter = Int(max_sweeps) * max(n, 6)
    m = n
    iter = 0
    stag = 0
    while m > 1
        iter += 1
        if iter > max_iter
            throw(MaslovEvansError(:generic_schur, :maxiter,
                "Complex Wilkinson-shift QR Schur iteration did not converge within $max_iter steps.";
                iterations = iter, diagnostic = abs(H[m, m - 1])))
        end
        l = m
        while l > 1
            s = abs(H[l - 1, l - 1]) + abs(H[l, l])
            iszero(s) && (s = norm(@view H[1:m, 1:m]))
            if abs(H[l, l - 1]) <= tol * s
                H[l, l - 1] = zero(Complex{T})
                break
            end
            l -= 1
        end
        if l == m
            m -= 1
            stag = 0
            continue
        end
        stag += 1
        mu = if stag % 10 == 0
            sm = abs(H[m, m - 1]) + (m >= 3 ? abs(H[m - 1, m - 2]) : zero(T))
            H[m, m] + Complex{T}(T(0.75) * sm, T(0.4375) * sm)
        elseif stag % 17 == 0
            H[m, m] + Complex{T}(-T(0.31) * abs(H[m, m - 1]), T(0.87) * abs(H[m, m - 1]))
        else
            _wilkinson_2x2(H[m - 1, m - 1], H[m - 1, m], H[m, m - 1], H[m, m])
        end
        c, s, _ = _givens_c(H[l, l] - mu, H[l + 1, l])
        _apply_givens_l!(H, l, l + 1, c, s, l, n)
        _apply_givens_r!(H, l, l + 1, c, s, 1, min(l + 2, m))
        _apply_givens_r!(Q, l, l + 1, c, s, 1, n)
        for k in (l + 1):(m - 1)
            c, s, r = _givens_c(H[k, k - 1], H[k + 1, k - 1])
            H[k, k - 1] = r
            H[k + 1, k - 1] = zero(Complex{T})
            _apply_givens_l!(H, k, k + 1, c, s, k, n)
            _apply_givens_r!(H, k, k + 1, c, s, 1, min(k + 2, m))
            _apply_givens_r!(Q, k, k + 1, c, s, 1, n)
        end
    end
    @inbounds for j in 1:(n - 1), i in (j + 1):n
        H[i, j] = zero(Complex{T})
    end
    vals = Complex{T}[H[i, i] for i in 1:n]
    return H, Q, vals
end

function _schur_swap_1x1!(S::Matrix{Complex{T}}, Q::Matrix{Complex{T}}, k::Int) where {T<:AbstractFloat}
    n = size(S, 1)
    a, b, d = S[k, k], S[k, k + 1], S[k + 1, k + 1]
    v1, v2 = b, d - a
    nv = hypot(abs(v1), abs(v2))
    iszero(nv) && return
    q11, q21 = v1 / nv, v2 / nv
    q12, q22 = -conj(q21), conj(q11)
    @inbounds for j in k:n
        sk, sk1 = S[k, j], S[k + 1, j]
        S[k, j] = conj(q11) * sk + conj(q21) * sk1
        S[k + 1, j] = conj(q12) * sk + conj(q22) * sk1
    end
    @inbounds for i in 1:(k + 1)
        si, si1 = S[i, k], S[i, k + 1]
        S[i, k] = si * q11 + si1 * q21
        S[i, k + 1] = si * q12 + si1 * q22
    end
    S[k + 1, k] = zero(Complex{T})
    @inbounds for i in 1:n
        qi, qi1 = Q[i, k], Q[i, k + 1]
        Q[i, k] = qi * q11 + qi1 * q21
        Q[i, k + 1] = qi * q12 + qi1 * q22
    end
    return nothing
end

function _reorder_schur!(S::Matrix{Complex{T}}, Q::Matrix{Complex{T}}, select::AbstractVector{Bool}) where {T<:AbstractFloat}
    n = size(S, 1)
    sel = collect(select)
    dest = 1
    for j in 1:n
        if sel[j]
            for k in (j - 1):-1:dest
                _schur_swap_1x1!(S, Q, k)
                sel[k], sel[k + 1] = sel[k + 1], sel[k]
            end
            dest += 1
        end
    end
    return S, Q
end

# Solve upper-triangular Sylvester equation S11 * X - X * S22 = S12 for X ∈ ℂ^{k × (n-k)}
function _solve_triangular_sylvester(S11::AbstractMatrix{Complex{T}}, S22::AbstractMatrix{Complex{T}},
                                     S12::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    k = size(S11, 1)
    m = size(S22, 1)
    X = zeros(Complex{T}, k, m)
    @inbounds for j in 1:m
        s22jj = S22[j, j]
        for i in k:-1:1
            rhs = S12[i, j]
            for l in (i + 1):k
                rhs -= S11[i, l] * X[l, j]
            end
            for r in 1:(j - 1)
                rhs += X[i, r] * S22[r, j]
            end
            denom = S11[i, i] - s22jj
            abs(denom) <= eps(T) * (abs(S11[i, i]) + abs(s22jj) + one(T)) &&
                throw(MaslovEvansError(:sylvester, :near_singular,
                    "Spectral gap between selected and complementary subspaces vanished.";
                    diagnostic = abs(denom)))
            X[i, j] = rhs / denom
        end
    end
    return X
end

"""
    generic_eigen(A::AbstractMatrix; vectors = true)

Compute eigenvalues and (when `vectors = true`) right eigenvectors of `A` in
arbitrary floating-point precision (`Float32`, `Float64`, `Double64`, or
`BigFloat`), returning `(; values, vectors)`.

```jldoctest
julia> using MaslovEvans

julia> sort(real.(generic_eigen([0.0 1.0; 4.0 0.0]; vectors = false).values)) ≈ [-2.0, 2.0]
true
```
"""
function generic_eigen(A::AbstractMatrix{S}; vectors::Bool = true) where {S<:Number}
    T = _real_scalar_type(S)
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch("generic_eigen requires a square matrix (got $(size(A)))."))
    n == 0 && return (; values = Complex{T}[], vectors = vectors ? Matrix{Complex{T}}(undef, 0, 0) : nothing)
    if T === Float32 || T === Float64
        Ac = Matrix{Complex{T}}(A)
        if vectors
            F = eigen(Ac)
            return (; values = Vector{Complex{T}}(F.values), vectors = Matrix{Complex{T}}(F.vectors))
        else
            return (; values = Vector{Complex{T}}(eigvals(Ac)), vectors = nothing)
        end
    end
    S_schur, Q, vals = generic_schur(A)
    if !vectors
        return (; values = vals, vectors = nothing)
    end
    V = Matrix{Complex{T}}(undef, n, n)
    snorm = max(norm(S_schur), one(T))
    tiny = eps(T) * snorm
    y = zeros(Complex{T}, n)
    for j in 1:n
        fill!(y, zero(Complex{T}))
        lam = S_schur[j, j]
        y[j] = one(Complex{T})
        for i in (j - 1):-1:1
            rhs = zero(Complex{T})
            @inbounds for l in (i + 1):j
                rhs -= S_schur[i, l] * y[l]
            end
            dv = S_schur[i, i] - lam
            abs(dv) <= tiny && (dv = Complex{T}(tiny, zero(T)))
            y[i] = rhs / dv
            ny = abs(y[i])
            if ny > T(1e10)
                y[i:j] ./= ny
            end
        end
        v = Q * y
        nv = norm(v)
        nv > zero(T) && (v ./= nv)
        V[:, j] .= v
    end
    return (; values = vals, vectors = V)
end

# Extract real orthonormal basis of an invariant subspace spanned by columns of U_c (closed under conjugation)
function _real_basis_from_complex(U_c::AbstractMatrix{Complex{T}}, k::Int) where {T<:AbstractFloat}
    m = size(U_c, 1)
    k == 0 && return Matrix{T}(undef, m, 0)
    # Collect real and imaginary parts of all columns, then select k independent vectors via pivoted MGS
    cand = Matrix{T}(undef, m, 2 * size(U_c, 2))
    @inbounds for j in 1:size(U_c, 2)
        for i in 1:m
            cand[i, 2j - 1] = real(U_c[i, j])
            cand[i, 2j] = imag(U_c[i, j])
        end
    end
    Q = zeros(T, m, k)
    used = falses(size(cand, 2))
    for col in 1:k
        best_j = 0
        best_n = zero(T)
        for j in 1:size(cand, 2)
            used[j] && continue
            v = cand[:, j]
            for p in 1:(col - 1)
                v .-= dot(@view(Q[:, p]), v) .* @view(Q[:, p])
            end
            nv = norm(v)
            if nv > best_n
                best_n = nv
                best_j = j
            end
        end
        best_j == 0 && throw(MaslovEvansError(:real_basis, :rank_deficient,
            "Could not extract $k real basis vectors from complex invariant subspace."; diagnostic = best_n))
        used[best_j] = true
        v = cand[:, best_j]
        for _ in 1:2
            for p in 1:(col - 1)
                v .-= dot(@view(Q[:, p]), v) .* @view(Q[:, p])
            end
        end
        Q[:, col] .= v ./ norm(v)
    end
    return Q
end

"""
    split_asymptotic_subspaces(A_inf::AbstractMatrix; tol = nothing)

Split a hyperbolic asymptotic spatial matrix `A_inf` into its strictly unstable
(`Re μ > tol`) and strictly stable (`Re μ < −tol`) invariant subspaces using an
ordered complex Schur decomposition and exact triangular Sylvester spectral
projections (immune to repeated or coalescing eigenvalues inside either
subspace).

Returns a named tuple containing `k_unstable`, `k_stable`, `eigenvalues`,
`unstable_values`, `stable_values`, `sigma_unstable` (`∑_{Re μ > 0} μ`),
`sigma_stable` (`∑_{Re μ < 0} μ`), orthonormal right bases `U_basis` and
`S_basis`, exact dual left bases `U_left` and `S_left` (`U_left * U_basis = I`),
and oblique spectral projections `P_unstable` and `P_stable`
(`P_unstable + P_stable = I`, `P_unstable^2 = P_unstable`), plus real
orthonormal bases `U_real` and `S_real` when `A_inf` is real.

```jldoctest
julia> using MaslovEvans, LinearAlgebra

julia> sp = split_asymptotic_subspaces([0.0 1.0; 4.0 0.0]);

julia> sp.k_unstable == 1 && sp.k_stable == 1 && abs(sp.sigma_unstable - 2.0) < 1e-13
true
```
"""
function split_asymptotic_subspaces(A_inf::AbstractMatrix{S}; tol::Union{Nothing, Real} = nothing) where {S<:Number}
    m = size(A_inf, 1)
    size(A_inf, 2) == m || throw(DimensionMismatch("Asymptotic matrix must be square (got $(size(A_inf)))."))
    T = _real_scalar_type(S)
    scale = max(generic_opnorm(A_inf), one(T))
    tv = tol === nothing ? T(64) * eps(T)^(T(3) / T(4)) * scale : T(tol)

    S_schur, Q, vals = generic_schur(A_inf)
    # Check hyperbolicity
    min_re = minimum(z -> abs(real(z)), vals; init = T(Inf))
    if min_re <= tv
        throw(MaslovEvansError(:split_asymptotic_subspaces, :non_hyperbolic,
            "Asymptotic matrix is not hyperbolic (smallest |Re μ| = $min_re <= tol = $tv); λ may lie on or near σ_ess.";
            diagnostic = min_re))
    end

    # Unstable subspace: Re μ > 0
    sel_u = Bool[real(S_schur[i, i]) > zero(T) for i in 1:m]
    k_u = count(sel_u)
    k_s = m - k_u

    Su, Qu = copy(S_schur), copy(Q)
    _reorder_schur!(Su, Qu, sel_u)
    U_basis = Matrix{Complex{T}}(Qu[:, 1:k_u])
    unstable_vals = Complex{T}[Su[i, i] for i in 1:k_u]
    stable_vals = Complex{T}[Su[i, i] for i in (k_u + 1):m]
    sigma_u = sum(unstable_vals; init = zero(Complex{T}))
    sigma_s = sum(stable_vals; init = zero(Complex{T}))

    if k_u == 0
        P_u = zeros(Complex{T}, m, m)
        U_left = zeros(Complex{T}, 0, m)
    elseif k_u == m
        P_u = Matrix{Complex{T}}(I, m, m)
        U_left = Matrix{Complex{T}}(U_basis')
    else
        X_u = _solve_triangular_sylvester(@view(Su[1:k_u, 1:k_u]),
                                          @view(Su[(k_u + 1):m, (k_u + 1):m]),
                                          @view(Su[1:k_u, (k_u + 1):m]))
        U_left = hcat(Matrix{Complex{T}}(I, k_u, k_u), X_u) * Qu'
        P_u = U_basis * U_left
    end

    # Stable subspace: Re μ < 0
    Ss, Qs = copy(S_schur), copy(Q)
    sel_s = Bool[real(S_schur[i, i]) < zero(T) for i in 1:m]
    _reorder_schur!(Ss, Qs, sel_s)
    S_basis = Matrix{Complex{T}}(Qs[:, 1:k_s])
    if k_s == 0
        P_s = zeros(Complex{T}, m, m)
        S_left = zeros(Complex{T}, 0, m)
    elseif k_s == m
        P_s = Matrix{Complex{T}}(I, m, m)
        S_left = Matrix{Complex{T}}(S_basis')
    else
        X_s = _solve_triangular_sylvester(@view(Ss[1:k_s, 1:k_s]),
                                          @view(Ss[(k_s + 1):m, (k_s + 1):m]),
                                          @view(Ss[1:k_s, (k_s + 1):m]))
        S_left = hcat(Matrix{Complex{T}}(I, k_s, k_s), X_s) * Qs'
        P_s = S_basis * S_left
    end

    is_real_mat = S <: Real || all(z -> abs(imag(z)) <= T(16) * eps(T) * scale, A_inf)
    U_real = is_real_mat ? _real_basis_from_complex(U_basis, k_u) : nothing
    S_real = is_real_mat ? _real_basis_from_complex(S_basis, k_s) : nothing

    return (;
        k_unstable = k_u,
        k_stable = k_s,
        eigenvalues = vals,
        unstable_values = unstable_vals,
        stable_values = stable_vals,
        sigma_unstable = sigma_u,
        sigma_stable = sigma_s,
        U_basis = U_basis,
        S_basis = S_basis,
        U_left = U_left,
        S_left = S_left,
        P_unstable = P_u,
        P_stable = P_s,
        U_real = U_real,
        S_real = S_real,
        min_real_part = min_re,
    )
end

"""
    symplectic_asymptotic_basis(B_inf::AbstractMatrix{<:Real}; tol = nothing)

Construct a real symplectic matrix `R ∈ Sp(2n, ℝ)` (`Rᵀ J R = J`) such that
the first `n` columns `R[:, 1:n]` span the stable subspace `S_∞` and the last
`n` columns `R[:, (n+1):2n]` span the unstable subspace `U_∞` of a hyperbolic
real Hamiltonian matrix `B_inf`, following [Chardard (2009)](@cite:Chardard2009a),
Section 2.4.4. Returns `(; R, R_inv, S_basis, U_basis, sigma_unstable, sigma_stable)`.

```jldoctest
julia> using MaslovEvans, LinearAlgebra

julia> B = [0.0 1.0; 4.0 0.0];

julia> sb = symplectic_asymptotic_basis(B);

julia> norm(sb.R' * canonical_J(1) * sb.R - canonical_J(1)) < 1e-14
true
```
"""
function symplectic_asymptotic_basis(B_inf::AbstractMatrix{<:Real}; tol::Union{Nothing, Real} = nothing)
    m = size(B_inf, 1)
    size(B_inf, 2) == m && iseven(m) && m >= 2 ||
        throw(DimensionMismatch("Expected an even-dimensional square real Hamiltonian matrix (got $(size(B_inf)))."))
    n = m ÷ 2
    T = _real_scalar_type(eltype(B_inf))
    sp = split_asymptotic_subspaces(B_inf; tol = tol)
    sp.k_unstable == n && sp.k_stable == n ||
        throw(MaslovEvansError(:symplectic_asymptotic_basis, :asymmetric_split,
            "Expected n = $n unstable and n = $n stable modes (got $(sp.k_unstable), $(sp.k_stable))."))
    S = sp.S_real::Matrix{T}
    U = sp.U_real::Matrix{T}
    # R = [S, U_tilde] satisfies Rᵀ J R = J = [0 -I; I 0] when Sᵀ J U_tilde = -I,
    # i.e. U_tilde = -U * (Sᵀ J U)⁻¹.
    N = symplectic_pairing_matrix(S, U)
    F = lu(N; check = false)
    issuccess(F) || throw(MaslovEvansError(:symplectic_asymptotic_basis, :singular_pairing,
        "Symplectic pairing Sᵀ J U between asymptotic stable and unstable subspaces is singular."))
    U_tilde = -U * (F \ Matrix{T}(I, n, n))
    R = hcat(S, U_tilde)
    # Exact symplectic inverse: R⁻¹ = -J Rᵀ J
    J = canonical_J(n, T)
    R_inv = -J * transpose(R) * J
    return (;
        R = R,
        R_inv = R_inv,
        S_basis = S,
        U_basis = U_tilde,
        sigma_unstable = real(sp.sigma_unstable),
        sigma_stable = real(sp.sigma_stable),
        split = sp,
    )
end

# --- WaveTimeSteppers-backed ODE step helper for spatial integration ---

# Advance an array state `y` from x0 to x1 with fixed steps using WaveTimeSteppers.jl
function _integrate_spatial_fixed!(
    y::AbstractArray,
    rhs!,
    x0::T,
    x1::T,
    steps::Int;
    integrator::Symbol = :rk4,
    callback = nothing,
) where {T<:AbstractFloat}
    steps >= 1 || throw(ArgumentError("steps must be >= 1 (got $steps)."))
    dx = (x1 - x0) / T(steps)
    prob = WaveTimeSteppers.SemilinearProblem(WaveTimeSteppers.NoLinear()) do rate, state, t
        rhs!(rate, state, t)
    end
    method = if integrator === :rk4
        WaveTimeSteppers.ClassicalRK4()
    elseif integrator === :midpoint
        WaveTimeSteppers.ImplicitMidpoint()
    elseif integrator === :dp54
        WaveTimeSteppers.LawsonDP54()
    else
        throw(ArgumentError("Unsupported spatial integrator :$integrator; choose :rk4, :midpoint, or :dp54."))
    end
    stepper = WaveTimeSteppers.TimeStepper(prob, y; method = method, start_time = x0)
    x = x0
    callback !== nothing && callback(0, x, y)
    for j in 1:steps
        x_next = j == steps ? x1 : x0 + T(j) * dx
        h = x_next - x
        WaveTimeSteppers.step!(y, stepper, h)
        x = x_next
        callback !== nothing && callback(j, x, y)
    end
    return y
end
