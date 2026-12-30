# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# All potentials are dimensionless. Keep the asymptotic coefficients separate
# from evaluations at a large finite x, especially for periodic interpolants.
function _bench_positive(x, name)
    isfinite(x) && x > 0 || throw(ArgumentError("$name must be finite and positive."))
    return float(x)
end

function _bench_hamiltonian(n, blocks, profile, mass, name; weight = mass, period = nothing)
    C = (x, λ) -> blocks(profile(x), λ)
    far = λ -> blocks(zero(eltype(mass)), λ)
    R = Diagonal(vcat(ones(eltype(mass), n), -ones(eltype(mass), n)))
    return HamiltonianSpatialSystem(n, C; C_minus = period === nothing ? far : nothing,
        dC_dlambda = (x, λ) -> mass, M = weight, reversor = R, period, profile, name)
end

function _bench_scalar(profile, potential, T, name; period = nothing)
    blocks = (v, λ) -> [λ-potential(v) 0; 0 one(T)]
    return _bench_hamiltonian(1, blocks, profile, T[1 0; 0 0], name; period)
end

"""
    poschl_teller_system(m::Integer = 2; c = 1.0)

Construct the Pöschl–Teller problem `−u″ + (c² − m(m+1) sech² x)u = λu`.
The shift sets the continuum threshold at `c²` and leaves the width fixed.
The state is `(u,u′)` and `profile(x)` returns `sech² x`. See
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Section 9.3.2, and
[Chardard (2009)](@cite:Chardard2009a), Appendix E, for the rescaled cubic case.

```jldoctest
julia> using MaslovEvans

julia> poschl_teller_system(3; c = 2).C(0, 0)[1,1]
8.0
```
"""
function poschl_teller_system(m::Integer = 2; c = 1.0)
    m >= 0 || throw(ArgumentError("The depth index must be nonnegative."))
    T = typeof(_bench_positive(c, "c"))
    return _bench_scalar(x -> sech(T(x))^2, v -> T(c)^2 - T(m)*(m+1)*v,
                         T, "Pöschl–Teller")
end

"""
    poschl_teller_eigenvalues(m::Integer = 2; c = 1.0)

Return the sorted bound energies `c² − j²` for `1 ⩽ j ⩽ m`. The zero
wavenumber resonance is excluded. See [Kapitula and Promislow (2013)](@cite:Kapitula2013),
Section 9.3.2.

```jldoctest
julia> using MaslovEvans

julia> poschl_teller_eigenvalues(3; c = 2) == [-5, 0, 3]
true
```
"""
function poschl_teller_eigenvalues(m::Integer = 2; c = 1.0)
    m >= 0 || throw(ArgumentError("The depth index must be nonnegative."))
    a = _bench_positive(c, "c")
    return [a^2 - oftype(a, j)^2 for j in m:-1:1]
end

"""
    poschl_teller_evans_exact(lambda; m = 2, c = 1.0)

Evaluate the transmission coefficient on the principal sheet with
`μ = √(c² − λ)`. The free Wronskian factor `−2μ` is divided out, so the
value at the edge is a limit. See [Kapitula and Promislow (2013)](@cite:Kapitula2013),
page 271.

```jldoctest
julia> using MaslovEvans

julia> iszero(poschl_teller_evans_exact(0.0; m = 3, c = 2))
true
```
"""
function poschl_teller_evans_exact(lambda; m::Integer = 2, c = one(float(real(lambda))))
    m >= 0 || throw(ArgumentError("The depth index must be nonnegative."))
    a = _bench_positive(c, "c")
    z = a^2 - lambda
    μ = sqrt(z isa Real && z < 0 ? complex(z) : z)
    D = one(μ)
    for j in 1:m
        D *= (μ - j)/(μ + j)
    end
    return D
end

# Each edge contributes cᵢ(eᵢ−eⱼ)(eᵢ−eⱼ)ᵀ. Two parallel edges add.
function _rd_graph(c_vec, precision = nothing)
    c = c_vec isa Real ? [c_vec] : collect(c_vec)
    isempty(c) && throw(ArgumentError("Supply at least one coupling."))
    T = precision === nothing ? float(eltype(c)) : precision
    w = T.(c)
    all(isfinite, w) || throw(ArgumentError("Couplings must be finite."))
    n = max(2, length(w))
    G = zeros(T, n, n)
    for i in eachindex(w)
        j = mod1(i+1, n)
        G[i,i] += w[i]
        G[j,j] += w[i]
        G[i,j] -= w[i]
        G[j,i] -= w[i]
    end
    return G
end

"""
    coupled_rd_system(c_vec; T = nothing)

Linearize the gradient reaction–diffusion equations at the common pulse
`vᵢ(x) = sech² x`. The state is `(v,v′)` and `λ` is the temporal growth
rate. A single weight `[p]` joins two components. A vector of length
`N ⩾ 2` specifies the successive edges of a ring, so `[p,0]` also
represents one edge. The profile returns the shared scalar pulse.

The graph Laplacian follows [Chardard et al. (2011)](@cite:Chardard2011a),
equation (7.5). The upper right block of the spatial generator is the
identity, correcting row three of (7.4). The cubic energy for every
component follows (12.1) of [Chardard and Bridges (2015)](@cite:Chardard2015).

```jldoctest
julia> using MaslovEvans

julia> coupled_rd_system([1.0, 2.0, 3.0]).n
3
```
"""
function coupled_rd_system(c_vec; T = nothing)
    G = _rd_graph(c_vec, T)
    n = size(G, 1)
    S = eltype(G)
    function blocks(v, λ)
        C = zeros(promote_type(S, typeof(λ)), 2n, 2n)
        C[1:n,1:n] .= -G
        for i in 1:n
            C[i,i] += 12v - 4 - λ
            C[n+i,n+i] = 1
        end
        return C
    end
    M = Diagonal(vcat(ones(S, n), zeros(S, n)))
    return _bench_hamiltonian(n, blocks, x -> sech(S(x))^2, -M,
                              "Coupled reaction–diffusion"; weight = M)
end

function _rd_transverse_shifts(G)
    n = size(G, 1)
    if n == 2
        return [2G[1,1]]
    elseif n == 3
        a, b, c = -G[1,2], -G[2,3], -G[3,1]
        # The square of the second difference restores permutation symmetry.
        γ = sqrt(((a-b)^2 + (b-c)^2 + (c-a)^2)/2)
        return [a+b+c+γ, a+b+c-γ]
    end
    vals = real.(last(generic_schur(G)))
    deleteat!(vals, argmin(abs.(vals))) # retain other zero modes of disconnected graphs
    return vals
end

"""
    coupled_rd_eigenvalues(c_vec)

Return all `3N` growth rates with multiplicity, including embedded
channel eigenvalues. A Laplacian eigenvalue `g` shifts `(−3,0,5)` by
`−g` as in [Chardard et al. (2011)](@cite:Chardard2011a), Section 7.
Only the finite symmetric matrix needs diagonalization for `N > 3`.

```jldoctest
julia> using MaslovEvans

julia> coupled_rd_eigenvalues([1.0]) == [-5, -3, -2, 0, 3, 5]
true
```
"""
function coupled_rd_eigenvalues(c_vec)
    G = _rd_graph(c_vec)
    shifts = push!(_rd_transverse_shifts(G), zero(eltype(G)))
    return sort!([v - g for g in shifts for v in (-3, 0, 5)])
end

"""
    coupled_rd_transversality_exact(p::Real; normalization = :published)
    coupled_rd_transversality_exact(c_vec::AbstractVector; normalization = :published)

Evaluate the explicit polynomial Jost normalizations of
[Chardard and Bridges (2015)](@cite:Chardard2015), Sections 7 and 12.
The three-component expression uses the sum of three squared differences
in (12.3). The option `:unit` instead sets the limiting stable-then-unstable
volume to one as in `lazutkin_treschev`, with the actual translation
tangent of `sech² x`. The published three-component product orders the
two frames oppositely. Swapping them reverses its sign in dimension six.

```jldoctest
julia> using MaslovEvans

julia> coupled_rd_transversality_exact(2.5) == 0
true
```
"""
coupled_rd_transversality_exact(p::Real; kwargs...) =
    coupled_rd_transversality_exact([p]; kwargs...)

function coupled_rd_transversality_exact(c_vec::AbstractVector; normalization = :published)
    G = _rd_graph(c_vec)
    n = size(G, 1)
    g = _rd_transverse_shifts(G)
    all(>(-4), g) || throw(DomainError(g, "The far field must be hyperbolic."))
    if normalization === :unit
        # Translation amplitudes are ±8√n. Their paired volume is −256n.
        return -prod(d -> poschl_teller_evans_exact(zero(d); m = 3, c = sqrt(4+d)), g) /
               (256n)
    elseif normalization !== :published || n > 3
        throw(ArgumentError("Choose :published for two or three components or :unit for any ring."))
    end
    f(d) = 2sqrt(4+d) * (d+3) * d * (d-5) / 225
    return n == 2 ? -2f(g[1]) : prod(f, g)
end


"""
    lwsw_system(c, nu; dim = 6, monotone = true)

Return the long-wave and short-wave resonance system of
[Chardard et al. (2011)](@cite:Chardard2011a), equations (6.4)–(6.5),
for `c > 4ν > 0`. The profile fields are `u,v,w` and the momenta are
`2u′,2v′,w′`. The four-dimensional reduction drops the phase component
`v`. Setting `monotone = false` reverses the long-wave spectral weight
as in the matrix on page 97 of [Chardard (2009)](@cite:Chardard2009a).
The six-dimensional extension retains the independent phase channel.

```jldoctest
julia> using MaslovEvans

julia> lwsw_system(1.0, 0.21; dim = 4, monotone = false).dC_dlambda(0,0)[2,2]
-1.0
```
"""
function lwsw_system(c::Real, nu::Real; dim = 6, monotone = true)
    dim in (4, 6) || throw(ArgumentError("Choose dim = 4 or 6."))
    T = float(promote_type(typeof(c), typeof(nu)))
    a, ν = T(c), T(nu)
    isfinite(a) && a > 4ν > 0 || throw(ArgumentError("The pulse requires c > 4ν > 0."))
    A = sqrt(2ν * (a - 4ν))
    n = dim ÷ 2
    wλ = monotone ? one(T) : -one(T)
    function profile(x)
        s = sech(sqrt(ν)*T(x))
        return (; u = A*s, v = zero(T), w = 2ν*s^2)
    end
    function blocks(p, λ)
        u, w = p isa Number ? (zero(T), zero(T)) : (p.u, p.w)
        C = zeros(promote_type(T, typeof(λ)), 2n, 2n)
        for j in 1:n-1
            C[j,j] = λ - 2ν + 2w
            C[n+j,n+j] = one(T)/2
        end
        C[1,n] = C[n,1] = 2u
        C[n,n] = wλ*λ - a + 6w
        C[2n,2n] = 1
        return C
    end
    M = Diagonal(vcat(ones(T, n-1), wλ, zeros(T, n)))
    return _bench_hamiltonian(n, blocks, profile, M, "Long-wave and short-wave resonance")
end

"""
    kdv7_system(branch = :sech6_sech4; T = Float64)

Construct the sixth-order Hessian for the Duffy and Parkes profiles
`:sech6_sech4` and `:sech6` in [Chardard et al. (2011)](@cite:Chardard2011a),
equations (8.9)–(8.14). The state is
`(u,u″−σu⁽⁴⁾,u″,u′−u‴+σu⁽⁵⁾,−u′,σu‴)`.
The spectral term acts on the perturbation `u`.

```jldoctest
julia> using MaslovEvans

julia> kdv7_system(:sech6).profile(0) ≈ 519750 / 769^2
true
```
"""
function kdv7_system(branch::Symbol = :sech6_sech4; T = Float64)
    mixed = branch === :sech6_sech4
    mixed || branch === :sech6 || throw(ArgumentError("Choose :sech6_sech4 or :sech6."))
    c, σ, A, k = mixed ?
        (T(710000)/2159^2, T(2159)/10000, T(1039500)/2159^2, sqrt(T(25)/2159)) :
        (T(180000)/769^2, T(769)/2500, T(519750)/769^2, sqrt(T(25)/1538))
    function profile(x)
        s = sech(k*T(x))^2
        return A*s^2*(s + mixed)
    end
    function blocks(v, λ)
        C = zeros(promote_type(T, typeof(λ)), 6, 6)
        C[1,1] = λ - c + v
        C[2,3] = C[3,2] = 1
        C[3,3] = C[4,5] = C[5,4] = C[5,5] = -1
        C[6,6] = inv(σ)
        return C
    end
    return _bench_hamiltonian(3, blocks, profile, Diagonal(T[1,0,0,0,0,0]), "KdV7 $branch")
end

"""
    kdv7_discriminant_locus(sigma)

Return the two real repeated-root branches `D_plus,D_minus` in speed
and their cusp, for `σ ⩽ 1/3`. The finite branch at zero is evaluated
without subtractive cancellation. The other diverges to `−∞`.
See [Chardard et al. (2011)](@cite:Chardard2011a), equation (8.11).

```jldoctest
julia> using MaslovEvans

julia> kdv7_discriminant_locus(0).D_plus
0.25
```
"""
function kdv7_discriminant_locus(sigma::Real)
    σ = float(sigma)
    a = one(σ)/3
    isfinite(σ) && σ <= a || throw(DomainError(σ, "Real branches require σ ⩽ 1/3."))
    r = σ == a ? zero(a) : sqrt(1 - 3σ)
    # Factor the numerators before dividing by (1−r²)².
    D_plus = (1 + 2r)/(3*(1 + r)^2)
    D_minus = iszero(σ) ? oftype(σ, -Inf) : (1 - 2r)*(1 + r)^2/(27σ^2)
    return (; D_plus, D_minus, cusp = (a, a))
end

"""
    good_boussinesq_system(s)

Return the four-dimensional travelling-wave problem in `(u,u′,u″,u‴)`
for `|s| < 1` from [Humpherys and Zumbrun (2006)](@cite:Humpherys2006a),
equations (34)–(37). The pulse is `3(1−s²) sech²(√(1−s²)x/2)/2`.
The two growing and two decaying modes are counted for `Re λ > 0`.

```jldoctest
julia> using MaslovEvans

julia> good_boussinesq_system(0.0).A(0, 0)[4,3]
-2.0
```
"""
function good_boussinesq_system(s::Real)
    abs(s) < 1 || throw(DomainError(s, "The speed must satisfy |s| < 1."))
    a = float(s)
    d = (1 - a)*(1 + a)
    k = sqrt(d)/2
    function blocks(u, ux, λ)
        uxx = d*u - u^2
        return [0 1 0 0; 0 0 1 0; 0 0 0 1; (-λ^2-2uxx) (2λ*a-4ux) (d-2u) 0]
    end
    function A(x, λ)
        y = k*oftype(k, x)
        u = (3d/2)*sech(y)^2
        return blocks(u, -2k*u*tanh(y), λ)
    end
    return GeneralSpatialSystem(4, A; A_minus = λ -> blocks(zero(a), zero(a), λ),
        k_unstable = 2, k_stable = 2, name = "Good Boussinesq")
end

function _burgers_scales(left, right, ν)
    left > right && isfinite(left) && isfinite(right) ||
        throw(ArgumentError("A compressive shock requires finite u_left > u_right."))
    _bench_positive(ν, "nu")
    T = float(promote_type(typeof(left), typeof(right), typeof(ν)))
    return (T(left) - T(right))/2, T(ν)
end

"""
    viscous_burgers_shock_system(u_left = 1.0, u_right = -1.0; nu = 1.0)

Use the integrated perturbation `(w,w′)` of the Burgers shock with
flux `u²/2`, speed `s = (u_left+u_right)/2` and half jump `a > 0`.
The profile relative to `s` is `−a tanh(ax/(2ν))`. Integration removes
the translational zero. See [Zumbrun (2011)](@cite:Bressan2011),
Section 4.1, pages 132–133.

```jldoctest
julia> using MaslovEvans

julia> viscous_burgers_shock_system().A_minus(0)[2,2]
1.0
```
"""
function viscous_burgers_shock_system(u_left::Real = 1.0, u_right::Real = -one(u_left);
                                      nu = one(float(u_left)))
    a, ν = _burgers_scales(u_left, u_right, nu)
    blocks(v, λ) = [0 1; λ/ν v/ν]
    A(x, λ) = blocks(-a*tanh(a*oftype(a,x)/(2ν)), λ)
    return GeneralSpatialSystem(2, A; A_minus = λ -> blocks(a, λ), A_plus = λ -> blocks(-a, λ),
        k_unstable = 1, k_stable = 1, name = "Integrated viscous Burgers shock")
end

"""
    burgers_shock_evans_exact(lambda; u_left = 1.0, u_right = -1.0, nu = 1.0)

Evaluate the integrated determinant at zero with left and right modes
`sech(kx) exp(±μx)`, where `k = (u_left−u_right)/(4ν)` and
`μ² = k² + λ/ν`. This normalization gives `−2μ`, before the additional
Kato rescaling of [Zumbrun (2011)](@cite:Bressan2011), page 133.

```jldoctest
julia> using MaslovEvans

julia> burgers_shock_evans_exact(0)
-1.0
```
"""
function burgers_shock_evans_exact(lambda; u_left = one(float(real(lambda))),
                                    u_right = -one(u_left), nu = one(float(u_left)))
    a, ν = _burgers_scales(u_left, u_right, nu)
    z = (a/(2ν))^2 + lambda/ν
    return -2sqrt(z isa Real && z < 0 ? complex(z) : z)
end

"""
    nls_soliton_system(omega = 1.0)

Linearize focusing cubic NLS about `Q = √(2ω) sech(√ω x)` as in
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Section 10.4.1.
The real and imaginary perturbations satisfy `λa = L₋b` and `λb = −L₊a`,
where `L₊ = −∂ₓ² + ω − 3Q²` and `L₋ = −∂ₓ² + ω − Q²`.
The signed momentum in `(a,b,a′,−b′)` keeps the spatial matrix symmetric
for the full growth-rate pencil. The spectral weight is indefinite.

```jldoctest
julia> using MaslovEvans

julia> nls_soliton_system(2).profile(0)
2.0
```
"""
function nls_soliton_system(omega::Real = 1.0)
    ω = _bench_positive(omega, "omega")
    T = typeof(ω)
    profile(x) = sqrt(2ω)*sech(sqrt(ω)*T(x))
    blocks(q, λ) = [(3q^2-ω) -λ 0 0; -λ (ω-q^2) 0 0; 0 0 1 0; 0 0 0 -1]
    M = T[0 -1 0 0; -1 0 0 0; 0 0 0 0; 0 0 0 0]
    return _bench_hamiltonian(2, blocks, profile, M, "Cubic NLS soliton")
end

"""
    perturbed_nls_edge_system(omega = 1.0, eps = 0.0)

Perturb the scalar NLS phase operator to
`−∂ₓ² + ω − (2+ε)ω sech²(√ω x)`. The lower edge is `λ = ω − γ²`.
The bounded threshold state at zero perturbation becomes a bound state
for small positive `ε` and a resonance for negative `ε`. See
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Sections 9.3.2 and 9.5.

```jldoctest
julia> using MaslovEvans

julia> perturbed_nls_edge_system().C_minus(1)[1,1] == 0
true
```
"""
function perturbed_nls_edge_system(omega::Real = 1.0, eps::Real = zero(omega))
    T = float(promote_type(typeof(omega), typeof(eps)))
    ω = _bench_positive(T(omega), "omega")
    isfinite(eps) || throw(ArgumentError("The perturbation must be finite."))
    return _bench_scalar(x -> sech(sqrt(ω)*T(x))^2, v -> ω*(1 - (2+T(eps))*v),
                         T, "Perturbed NLS phase operator")
end

# Descending amplitude transformation, with angles measured in radians.
function _bench_agm(m)
    a, b = one(m), sqrt(1-m)
    ratios = typeof(m)[]
    while abs(a - b) > eps(one(m))*a
        push!(ratios, (a-b)/(a+b))
        a, b = (a+b)/2, sqrt(a*b)
        length(ratios) < 64 || throw(MaslovEvansError(:agm, :nonconvergence,
            "The elliptic arithmetic-geometric mean did not converge."))
    end
    return (; K = oftype(m, π)/(2a), a, ratios)
end

function _bench_jacobi(x, m, agm)
    K = agm.K
    u = rem(x, 4K, RoundNearest)
    θ = agm.a*u * (1 << length(agm.ratios))
    for r in Iterators.reverse(agm.ratios)
        θ = (θ + asin(r*sin(θ)))/2
    end
    cn = cos(θ)
    return (; cn, dn = sqrt((1-m) + m*cn^2))
end

"""
    kdv_cnoidal_system(m = 0.5; c = nothing)

Construct the periodic KdV Hessian `−∂ₓ² + c − 6Q` with period `2K(m)`
for the cnoidal wave of [Korteweg and de Vries (1895)](@cite:Korteweg1895).
The elliptic parameter is the squared modulus, `0 ⩽ m < 1`. The default
speed `4(2m−1)` gives `Q = 2m cn²(x|m)`. Changing the speed adds the
corresponding constant background. The arithmetic-geometric mean follows
[Milne-Thomson (1964)](@cite:Abramowitz1964), Section 16.4.

```jldoctest
julia> using MaslovEvans

julia> s = kdv_cnoidal_system();

julia> s.profile(0) ≈ s.profile(s.period)
true
```
"""
function kdv_cnoidal_system(m::Real = 0.5; c = nothing)
    0 <= m < 1 || throw(DomainError(m, "The elliptic parameter must lie in [0,1)."))
    p = float(m)
    T = typeof(p)
    agm = _bench_agm(p)
    c0 = 4*(2p-1)
    speed = c === nothing ? c0 : T(c)
    isfinite(speed) || throw(ArgumentError("The speed must be finite."))
    profile(x) = (speed-c0)/6 + 2p*_bench_jacobi(T(x), p, agm).cn^2
    return _bench_scalar(profile, v -> speed - 6v, T, "Cnoidal KdV"; period = 2agm.K)
end


# Use a dealiased Fourier projection. Real a[k+1] represents the coefficient
# of exp(ikπx/L) in an even wave. Complex coefficients retain both quadratures.
struct _KawaharaProfile{T,V}
    L::T
    coefficients::Vector{V}
    residual::T
    centers::Vector{T}
end

function (f::_KawaharaProfile{T})(x::Real, order::Integer) where T
    order >= 0 || throw(ArgumentError("Derivative order must be nonnegative."))
    h = T(π)/f.L
    θ = h*T(x)
    a = f.coefficients
    y = complex(zero(T))
    z = cis(θ)
    # Backward evaluation needs only one trigonometric call.
    for j in length(a)-1:-1:1
        v = order == 0 ? a[j+1] : a[j+1] * (im*(j*h))^order
        y = z*(y+v)
    end
    return 2real(y) + (order == 0 ? real(a[1]) : zero(T))
end
(f::_KawaharaProfile)(x::Real; derivative::Integer = 0) = f(x, derivative)

@inline function _kw_coeff(a, j)
    abs(j) >= length(a) && return zero(eltype(a))
    return j < 0 ? conj(a[1-j]) : a[1+j]
end

# This convolution is identical to projecting the squared interpolant on a
# sufficiently padded collocation grid. The extra frequencies measure the
# residual *between* nodes and cannot alias back into the equations.
function _kw_residual(a, diagonal; tail = false)
    m = length(a)-1
    r = similar(a, (tail ? 2m : m)+1)
    for k in 0:length(r)-1
        s = zero(eltype(a))
        for j in k-m:fld(k-1,2)
            s += _kw_coeff(a,j)*_kw_coeff(a,k-j)
        end
        s *= 2
        iseven(k) && (s += a[1+k÷2]^2)
        r[k+1] = k <= m ? diagonal[k+1]*a[k+1] - s : -s
    end
    return r
end

# Border the asymmetric Newton problem by the translation tangent. This
# fixes a phase without suppressing any physical sine mode.
function _kw_factor(a, diagonal, m)
    T = eltype(diagonal)
    asym = eltype(a) <: Complex
    d = asym ? 2m+2 : m+1
    J = zeros(T, d, d)
    for k in 0:m, j in 0:m
        v = -2*_kw_coeff(a, k-j) + (j == k ? diagonal[k+1] : zero(T))
        w = j == 0 ? zero(v) : -2*_kw_coeff(a, k+j)
        J[k+1,j+1] = real(v+w)
        if asym
            j > 0 && (J[k+1,m+1+j] = -imag(v-w))
            k > 0 && (J[m+1+k,j+1] = imag(v+w))
            k*j > 0 && (J[m+1+k,m+1+j] = real(v-w))
        end
    end
    if asym
        for k in 1:m
            J[end,k+1] = J[k+1,end] = -k*imag(a[k+1])
            J[end,m+1+k] = J[m+1+k,end] = k*real(a[k+1])
        end
    end
    F = lu(J; check = false)
    issuccess(F) || throw(MaslovEvansError(:kawahara, :singular,
        "The Fourier Jacobian is singular. Check the pulse separations and the interval."))
    return F
end

function _kw_update!(a, r, diagonal, m, F)
    if eltype(a) <: Complex
        rhs = vcat(real.(r[1:m+1]), imag.(r[2:m+1]), zero(eltype(diagonal)))
        δ = F \ rhs
        a[1] -= δ[1]
        for j in 1:m
            a[j+1] -= complex(δ[j+1], δ[m+1+j])
        end
    else
        a[1:m+1] .-= F \ r[1:m+1]
    end
    for j in m+2:length(a)
        a[j] -= r[j]/diagonal[j]
    end
end

function _kw_newton!(a, diagonal, m, tol; freeze = false)
    F = nothing
    err = oftype(tol, Inf)
    for it in 1:64
        r = _kw_residual(a, diagonal)
        err = 2sum(abs,r)
        if err <= tol
            2sum(abs,a) > sqrt(tol) || throw(MaslovEvansError(:kawahara, :trivial,
                "Newton iteration reached the zero solution."))
            return a
        end
        isfinite(err) && err < 1e6 || break
        if !freeze || isnothing(F)
            F = _kw_factor(a, diagonal, m)
        end
        _kw_update!(a, r, diagonal, m, F)
    end
    throw(MaslovEvansError(:kawahara, :nonconvergence,
        "The selected Fourier branch did not converge. Check the domain and pulse code.";
        iterations = 64, diagnostic = err))
end

_kw_symbol(p, h, m) = [1 + (h*j)^2*(p+(h*j)^2) for j in 0:m]

function _kw_fundamental(p::T, h, m, tol) where T
    # Start at the explicit sech⁴ wave at P = 13/6 and c = 1. Its
    # Fourier integral follows by two differentiations of sech².
    b = sqrt(T(24))
    a = zeros(T, m+1)
    a[1] = (T(35)/24)*b*(4h/(6T(π)))
    for j in 1:m
        z = j*h*b
        a[j+1] = a[1]*(1+z^2/4)*(T(π)*z/2)/sinh(T(π)*z/2)
    end
    p0 = T(13)/6
    stages = max(1, ceil(Int, 4abs(p-p0)))
    for j in 1:stages
        q = j == stages ? p : p0 + (p-p0)*j/stages
        _kw_newton!(a, _kw_symbol(q,h,m), m, j == stages ? tol : sqrt(tol))
    end
    return a
end

# Locate stationary overlaps of the computed fundamental, in increasing
# order of separation. These give starting guesses, never final profiles.
function _kw_centers(a, diagonal, h, codes)
    T = eltype(a)
    coeff = [j*diagonal[j+1]*abs2(a[j+1]) for j in 1:length(a)-1]
    force(s) = sum(j -> coeff[j]*sin(j*h*s), eachindex(coeff))
    roots = T[]
    lo = T(1)/8
    fl = force(lo)
    for i in 2:floor(Int, 8T(π)/h)-1
        hi = T(i)/8
        fh = force(hi)
        if signbit(fl) != signbit(fh)
            l, r = lo, hi
            for _ in 1:32
                mid = (l+r)/2
                if signbit(force(mid)) == signbit(fl)
                    l = mid
                else
                    r = mid
                end
            end
            push!(roots, (l+r)/2)
            length(roots) == maximum(codes) && break
        end
        lo, fl = hi, fh
    end
    length(roots) >= maximum(codes) || throw(ArgumentError("Increase L to resolve these pulse gaps."))
    centers = cumsum(vcat(zero(T), roots[codes]))
    centers[end] < T(π)/h || throw(ArgumentError("Increase L to isolate the pulse train from its copies."))
    return centers .- centers[end]/2
end

function _kw_solve(P, codes, c, L, N, tol)
    T = typeof(float(P))
    speed = _bench_positive(T(c), "c")
    half = _bench_positive(T(L), "L")
    N isa Integer && N >= 16 || throw(ArgumentError("N must be an integer of at least 16."))
    all(>(0), codes) || throw(ArgumentError("Separation codes must be positive integers."))
    scale = sqrt(sqrt(speed))
    p = T(P)/sqrt(speed)
    isfinite(p) && p > -2 || throw(DomainError(p, "The zero state must be hyperbolic."))
    isempty(codes) || p < 2 || throw(DomainError(p, "Multiple pulses require oscillatory tails."))
    h = T(π)/(half*scale)
    target = tol === nothing ? 128eps(T) : _bench_positive(T(tol), "tol")/speed^2
    limit = (N÷2)*max(1, cld(precision(one(T)),128))
    m = min(limit, max(12, ceil(Int, 4/h)))
    start = isempty(codes) ? p : max(p, -T(3)/2)
    diagonal = _kw_symbol(start,h,m)
    a = _kw_fundamental(start,h,m,target/4)
    centers = T[0]
    if !isempty(codes)
        centers = _kw_centers(a, diagonal, h, codes)
        if codes == reverse(codes)
            a = [a[k+1]*sum(x -> cos(k*h*x), centers) for k in 0:m]
        else
            a = [a[k+1]*sum(x -> cis(-k*h*x), centers) for k in 0:m]
        end
        _kw_newton!(a, diagonal, m, target/4)
        stages = ceil(Int, 40*(start-p))
        for i in 1:stages
            q = i == stages ? p : start+(p-start)*i/stages
            diagonal = _kw_symbol(q,h,m)
            _kw_newton!(a, diagonal, m, target/4)
        end
    end
    # The quartic symbol makes the diagonal inverse a contraction at high
    # frequency. Retain the dense low block and enlarge only the Fourier tail.
    M = m
    while true
        r = _kw_residual(a, diagonal; tail = true)
        err = 2sum(abs, r) - abs(r[1])
        if err <= target
            return _KawaharaProfile(half, speed .* a, speed^2*err, centers ./ scale)
        end
        M >= limit && throw(MaslovEvansError(:kawahara, :underresolved,
            "Increase N to resolve the Fourier tail at the requested tolerance.";
            diagnostic = speed^2*err))
        M = min(limit, 2M)
        append!(a, zeros(eltype(a), M+1-length(a)))
        diagonal = _kw_symbol(p,h,M)
        _kw_newton!(a, diagonal, m, target/4; freeze = true)
    end
end

"""
    kawahara_solitary_profile(P; c = 1.0, L = 30.0, N = 512, tol = nothing)

Approximate the single pulse of [Kawahara (1972)](@cite:Kawahara1972),
equation (6), scaled to `φ⁽⁴⁾ − Pφ″ + cφ − φ² = 0`. Use an even periodic
Fourier polynomial on `[−L,L]`, following the periodic
approximation in [Chardard (2009)](@cite:Chardard2009a), pages 60–63.
The solver uses the precision of `P`. The mode limit is `floor(N/2)`
per 128 bits of precision, rounded up to a whole block.
The call `f(x,j)` differentiates the series `j` times. The field
`f.residual` estimates a uniform ODE residual from all Fourier coefficients
of the defect. It excludes roundoff and error from periodic truncation.
Check localization separately by increasing `L` at fixed grid spacing.

```jldoctest
julia> using MaslovEvans

julia> f = kawahara_solitary_profile(13/6);

julia> abs(f(0) - 35/24) < 1e-10
true
```
"""
function kawahara_solitary_profile(P::Real; c = 1.0, L = 30.0, N = 512, tol = nothing)
    return _kw_solve(P, Int[], c, L, N, tol)
end

"""
    kawahara_multipulse_profile(P, separations; c = 1.0, L = 50.0, N = 1024, tol = nothing)

Solve for a localized train with positive integer gap codes, as in
[Chardard (2009)](@cite:Chardard2009a), Section 3.5. The codes select
successive stationary overlaps as initial guesses. Asymmetric trains
use sine and cosine modes with a phase condition. The field `centers` gives
the initial peak locations. A small residual tests the equation only.
Check the resulting branch and localization before assigning a Morse count.

```jldoctest
julia> using MaslovEvans

julia> f = kawahara_multipulse_profile(-1.5, [1]);

julia> f(2) > f(0)
true
```
"""
function kawahara_multipulse_profile(P::Real, separations::AbstractVector{<:Integer};
                                     c = 1.0, L = 50.0, N = 1024, tol = nothing)
    return _kw_solve(P, Int.(separations), c, L, N, tol)
end


"""
    kawahara_hamiltonian_system(P; c = 1.0, profile = nothing, kwargs...)

Return the Hessian pencil `u⁽⁴⁾−Pu″+(c−2φ)u = λu` of
[Chardard (2009)](@cite:Chardard2009a), equation (3.3.14).
The state `(u,u″,Pu′−u‴,−u′)` gives a positive spectral weight.
Pass a callable pulse or supply the single-pulse solver keywords.

```jldoctest
julia> using MaslovEvans

julia> kawahara_hamiltonian_system(-1.5).n
2
```
"""
function kawahara_hamiltonian_system(P::Real; c = 1.0, profile = nothing, kwargs...)
    p = float(P)
    T = typeof(p)
    a = _bench_positive(T(c), "c")
    f = isnothing(profile) ? kawahara_solitary_profile(p; c = a, kwargs...) : profile
    blocks(v, λ) = [(λ-a+2v) 0 0 0; 0 1 0 0; 0 0 0 -1; 0 0 -1 -p]
    return _bench_hamiltonian(2, blocks, f, Diagonal(T[1,0,0,0]), "Kawahara Hessian")
end

"""
    kawahara_spectral_system(P; c = 1.0, profile = nothing, kwargs...)

Represent `∂ₓLu = λu` from [Chardard (2009)](@cite:Chardard2009a),
equation (3.6.20), using the reflected coordinate `ξ = −x` and state
`(u,uξ,uξξ,uξξξ,Lu)`. Thus `(Lu)ξ = −λu` and the supplied profile
is evaluated at `−ξ`. The far-field polynomial
`μ⁵ − Pμ³ + cμ + λ` has two growing and three decaying modes for
`Re λ > 0`. The original spatial orientation exchanges these counts.

```jldoctest
julia> using MaslovEvans

julia> kawahara_spectral_system(-1.5).k_unstable
2
```
"""
function kawahara_spectral_system(P::Real; c = 1.0, profile = nothing, kwargs...)
    p = float(P)
    T = typeof(p)
    a = _bench_positive(T(c), "c")
    f = isnothing(profile) ? kawahara_solitary_profile(p; c = a, kwargs...) : profile
    blocks(v, λ) = [0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; (2v-a) 0 p 0 1; -λ 0 0 0 0]
    return GeneralSpatialSystem(5, (ξ, λ) -> blocks(f(-ξ), λ);
        A_minus = λ -> blocks(zero(T), λ), k_unstable = 2, k_stable = 3,
        name = "Kawahara temporal spectrum in reflected space")
end

