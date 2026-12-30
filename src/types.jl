# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Core problem descriptions, error types, and structured result containers for MaslovEvans.jl.

"""
    MaslovEvansError{T<:AbstractFloat} <: Exception

Structured diagnostic error thrown when a spatial-ODE stability calculation
fails to converge, encounters a point of the essential spectrum, loses
hyperbolicity, or receives an invalid mathematical specification.

Fields: `method::Symbol`, `reason::Symbol`, `message::String`,
`iterations::Int`, and `diagnostic::T`.

```jldoctest
julia> using MaslovEvans

julia> err = MaslovEvansError(:evans_function, :non_hyperbolic, "On essential spectrum.");

julia> err isa MaslovEvansError && err.reason === :non_hyperbolic
true
```
"""
struct MaslovEvansError{T<:AbstractFloat} <: Exception
    method::Symbol
    reason::Symbol
    message::String
    iterations::Int
    diagnostic::T
end

function MaslovEvansError(method::Symbol, reason::Symbol, message::AbstractString;
                          iterations::Integer = 0, diagnostic::Real = NaN)
    T = diagnostic isa AbstractFloat ? typeof(diagnostic) : Float64
    return MaslovEvansError{T}(method, reason, String(message), Int(iterations), T(diagnostic))
end

function Base.showerror(io::IO, err::MaslovEvansError)
    print(io, "MaslovEvansError(", err.method, ", :", err.reason, "): ", err.message)
    if err.iterations > 0 || isfinite(err.diagnostic)
        print(io, " [iterations = ", err.iterations, ", diagnostic = ", err.diagnostic, "]")
    end
end

"""
    AbstractSpatialSystem

Abstract supertype for one-dimensional linear spatial ordinary differential
equations `u_x = A(x, λ) u` arising from linearizing a wave PDE about a
steady, travelling, periodic, or front profile.

```jldoctest
julia> using MaslovEvans

julia> poschl_teller_system(2) isa AbstractSpatialSystem
true
```
"""
abstract type AbstractSpatialSystem end

"""
    HamiltonianSpatialSystem(n, C; C_minus = nothing, C_plus = nothing,
        dC_dlambda = nothing, M = nothing, B = nothing, reversor = nothing,
        period = nothing, profile = nothing, name = "HamiltonianSpatialSystem")

Represent a canonical linear Hamiltonian spatial system on `ℝ^{2n}`:

```text
J u_x = C(x, λ) u,      J = [0  −I_n;  I_n  0],      C(x, λ)ᵀ = C(x, λ),
```

equivalently `u_x = B(x, λ) u` with `B(x, λ) = J⁻¹ C(x, λ) = [0 I_n; −I_n 0] C(x, λ)`
following [Chardard et al. (2011)](@cite:Chardard2011a), equations (1.1)–(1.3).

Here `C(x, λ)` returns a real symmetric `2n × 2n` matrix (or complex symmetric
when evaluated at complex `λ`). Supply `C_minus(λ)` and `C_plus(λ)` for the
asymptotic limits as `x → −∞` and `x → +∞` (when omitted for a homoclinic pulse
they default to evaluating `C(±1e6, λ)` or `C_minus` if only one is supplied).
Optional `dC_dlambda(x, λ)` returns `∂_λ C(x, λ)` for exact monotonicity
classification; optional `M` returns the symmetric mass matrix in
`C(x, λ) = H″(x) − λ M` (or `+ λ M`) for Lazutkin–Treschev `D′(0)` evaluations.
For spatially periodic systems set `period = L > 0`.

```jldoctest
julia> using MaslovEvans

julia> sys = poschl_teller_system(2);

julia> sys.n == 1 && sys isa HamiltonianSpatialSystem
true
```
"""
struct HamiltonianSpatialSystem{FC,FM,FP,FD,FW,FB,FR,FPR,TP} <: AbstractSpatialSystem
    n::Int
    C::FC
    C_minus::FM
    C_plus::FP
    dC_dlambda::FD
    M::FW
    B::FB
    reversor::FR
    period::TP
    profile::FPR
    name::String
end

function HamiltonianSpatialSystem(
    n::Integer,
    C;
    C_minus = nothing,
    C_plus = nothing,
    dC_dlambda = nothing,
    M = nothing,
    B = nothing,
    reversor = nothing,
    period::Union{Nothing, Real} = nothing,
    profile = nothing,
    name::AbstractString = "HamiltonianSpatialSystem",
)
    n_i = Int(n)
    n_i >= 1 || throw(ArgumentError("Half-dimension n must be a positive integer (got $n_i)."))
    if period !== nothing && !(isfinite(period) && period > 0)
        throw(ArgumentError("Spatial period must be finite and positive (got $period)."))
    end
    cm = C_minus === nothing ? (λ -> C(-real(float(one(λ))) * 1000, λ)) : C_minus
    cp = C_plus === nothing ? (C_minus === nothing ? (λ -> C(real(float(one(λ))) * 1000, λ)) : C_minus) : C_plus
    return HamiltonianSpatialSystem(n_i, C, cm, cp, dC_dlambda, M, B, reversor, period, profile, String(name))
end

Base.show(io::IO, sys::HamiltonianSpatialSystem) =
    print(io, "HamiltonianSpatialSystem(", sys.name, ", 2n = ", 2 * sys.n,
          sys.period === nothing ? ", whole-line)" : ", period = $(sys.period))")

"""
    GeneralSpatialSystem(dim, A; A_minus = nothing, A_plus = nothing,
        k_unstable = nothing, k_stable = nothing, name = "GeneralSpatialSystem")

Represent a general (possibly non-Hamiltonian, viscous, or dissipative)
first-order linear spatial ODE system on `ℂ^m`:

```text
u_x = A(x, λ) u,      lim_{x → ±∞} A(x, λ) = A_±(λ),
```

following [Alexander et al. (1990)](@cite:Alexander1990) and
[Humpherys and Zumbrun (2006)](@cite:Humpherys2006a), Section 2.

Here `A(x, λ)` returns an `m × m` matrix preserving the precision of `(x, λ)`.
Supply `A_minus(λ)` and `A_plus(λ)` for the asymptotic limits at `x → −∞` and
`x → +∞` (for a pulse with `A_minus == A_plus`, passing `A_minus` alone sets
both). Optional `k_unstable` and `k_stable` record the expected unstable
dimension at `−∞` and stable dimension at `+∞` (`k_unstable + k_stable == dim`).

```jldoctest
julia> using MaslovEvans

julia> sys = good_boussinesq_system(0.4);

julia> sys.dim == 4 && sys isa GeneralSpatialSystem
true
```
"""
struct GeneralSpatialSystem{FA,FL,FR} <: AbstractSpatialSystem
    dim::Int
    A::FA
    A_minus::FL
    A_plus::FR
    k_unstable::Union{Nothing, Int}
    k_stable::Union{Nothing, Int}
    name::String
end

function GeneralSpatialSystem(
    dim::Integer,
    A;
    A_minus = nothing,
    A_plus = nothing,
    k_unstable::Union{Nothing, Integer} = nothing,
    k_stable::Union{Nothing, Integer} = nothing,
    name::AbstractString = "GeneralSpatialSystem",
)
    m = Int(dim)
    m >= 2 || throw(ArgumentError("System dimension must be at least 2 (got $m)."))
    am = A_minus === nothing ? (λ -> A(-real(float(one(λ))) * 1000, λ)) : A_minus
    ap = A_plus === nothing ? (A_minus === nothing ? (λ -> A(real(float(one(λ))) * 1000, λ)) : A_minus) : A_plus
    ku = k_unstable === nothing ? nothing : Int(k_unstable)
    ks = k_stable === nothing ? nothing : Int(k_stable)
    if ku !== nothing && !(1 <= ku < m)
        throw(ArgumentError("k_unstable must lie in 1:(dim-1) (got $ku for dim = $m)."))
    end
    if ks !== nothing && !(1 <= ks < m)
        throw(ArgumentError("k_stable must lie in 1:(dim-1) (got $ks for dim = $m)."))
    end
    if ku !== nothing && ks !== nothing && ku + ks != m
        throw(ArgumentError("Expected k_unstable + k_stable == dim ($ku + $ks != $m)."))
    end
    return GeneralSpatialSystem(m, A, am, ap, ku, ks, String(name))
end

Base.show(io::IO, sys::GeneralSpatialSystem) =
    print(io, "GeneralSpatialSystem(", sys.name, ", dim = ", sys.dim, ")")

"""
    SturmLiouvilleProblem(n, C, a, b, left_frame, right_frame; name = "SturmLiouvilleProblem")

Represent a regular `2n`-dimensional linear Hamiltonian Sturm–Liouville
boundary-value problem on a compact interval `[a, b]`:

```text
J u_x = C(x, λ) u,      u(a) ∈ Range(left_frame),      u(b) ∈ Range(right_frame),
```

where `left_frame` and `right_frame` are `2n × n` Lagrangian frames spanning
separated self-adjoint boundary subspaces following
[Chardard (2009)](@cite:Chardard2009a), Appendix G, and
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Sections 8.1–8.3.
The frame entries and floating-point endpoints determine the working
precision. Integer endpoints leave the frame precision unchanged.

```jldoctest
julia> using MaslovEvans

julia> v = [0.0; 1.0;;];

julia> SturmLiouvilleProblem(1, (x, λ) -> [λ 0.0; 0.0 1.0], 0.0, 1.0, v, v).n
1
```
"""
struct SturmLiouvilleProblem{FC,T<:AbstractFloat}
    n::Int
    C::FC
    a::T
    b::T
    left_frame::Matrix{T}
    right_frame::Matrix{T}
    name::String
end

function SturmLiouvilleProblem(
    n::Integer,
    C,
    a::Real,
    b::Real,
    left_frame::AbstractMatrix{<:Real},
    right_frame::AbstractMatrix{<:Real};
    name::AbstractString = "SturmLiouvilleProblem",
)
    n_i = Int(n)
    n_i >= 1 || throw(ArgumentError("Half-dimension n must be positive (got $n_i)."))
    size(left_frame) == (2n_i, n_i) || throw(DimensionMismatch("left_frame must have size $(2n_i) × $n_i."))
    size(right_frame) == (2n_i, n_i) || throw(DimensionMismatch("right_frame must have size $(2n_i) × $n_i."))
    T = promote_type(eltype(left_frame), eltype(right_frame))
    a isa AbstractFloat && (T = promote_type(T, typeof(a)))
    b isa AbstractFloat && (T = promote_type(T, typeof(b)))
    T = float(T)
    a_t, b_t = T(a), T(b)
    a_t < b_t || throw(ArgumentError("Interval endpoints must satisfy a < b (got $a_t, $b_t)."))
    return SturmLiouvilleProblem{typeof(C), T}(
        n_i, C, a_t, b_t, Matrix{T}(left_frame), Matrix{T}(right_frame), String(name)
    )
end

Base.show(io::IO, prob::SturmLiouvilleProblem) =
    print(io, "SturmLiouvilleProblem(", prob.name, ", 2n = ", 2 * prob.n, ", [", prob.a, ", ", prob.b, "])")

"""
    ExteriorAlgebraPlan

Precomputed sparse transition table for the additive `k`-th compound matrix
`A^(k)` acting on `∧^k(ℂ^m)` in lexical multi-index order, together with the
lexical basis tuples and (when `m = 2k`) the Hodge-dual Plücker–Maslov linear
form coefficients of [Chardard et al. (2011)](@cite:Chardard2011a),
Sections 3 and 4.

```jldoctest
julia> using MaslovEvans

julia> p = compound_plan(4, 2); p isa ExteriorAlgebraPlan && p.dim == 6
true
```
"""
struct ExteriorAlgebraPlan
    m::Int
    k::Int
    dim::Int
    basis::Vector{Vector{Int}}
    diag_indices::Vector{Vector{Int}}
    offdiag_src::Vector{Int}
    offdiag_dst::Vector{Int}
    offdiag_row::Vector{Int}
    offdiag_col::Vector{Int}
    offdiag_sign::Vector{Int8}
end

Base.show(io::IO, p::ExteriorAlgebraPlan) =
    print(io, "ExteriorAlgebraPlan(∧^", p.k, "(ℂ^", p.m, "), dim = ", p.dim,
          ", offdiag = ", length(p.offdiag_src), ")")

"""
    MonotonicityVerdict{T<:AbstractFloat}

Classification of the sign-definiteness of `∂_λ C(x, λ)` across the spatial
domain, determining whether the Maslov index is a monotone exact eigenvalue
counter (`exact_count_valid == true`) or supplies only a lower bound as in the
non-monotone operator of [Chardard (2009)](@cite:Chardard2009a), Section 4.2.

```jldoctest
julia> using MaslovEvans

julia> v = check_monotonicity(poschl_teller_system(2), [-1.0, 0.0, 1.0], 0.0);

julia> v isa MonotonicityVerdict && v.exact_count_valid
true
```
"""
struct MonotonicityVerdict{T<:AbstractFloat}
    status::Symbol
    min_eigenvalue::T
    max_eigenvalue::T
    exact_count_valid::Bool
    summary::String
end

Base.show(io::IO, v::MonotonicityVerdict) =
    print(io, "MonotonicityVerdict(:", v.status, ", exact_count_valid = ", v.exact_count_valid,
          ", range = [", v.min_eigenvalue, ", ", v.max_eigenvalue, "])")

"""
    SubangleCrossing{T<:AbstractFloat}

Record of a conjugate-point crossing where a Souriau subangle `e^{i κ_j(x)}`
passes through `1` (`U(x, λ) ∩ V_ref ≠ {0}`), carrying location `x`,
signed contribution `sign ∈ {-1, 0, +1}`, local intersection multiplicity,
and the crossing subangle index.

```jldoctest
julia> using MaslovEvans

julia> c = SubangleCrossing(0.0, 1, 1, 1, 2.0);

julia> c isa SubangleCrossing && c.sign == 1
true
```
"""
struct SubangleCrossing{T<:AbstractFloat}
    x::T
    sign::Int
    multiplicity::Int
    subangle_index::Int
    quadratic_slope::T
end

Base.show(io::IO, c::SubangleCrossing) =
    print(io, "SubangleCrossing(x = ", c.x, ", sign = ", c.sign,
          ", mult = ", c.multiplicity, ", index = ", c.subangle_index, ")")

"""
    MaslovResult{T<:AbstractFloat}

Structured result of a homoclinic or solitary-wave Maslov–Evans computation at a
real spectral parameter `λ`, carrying `maslov_index` (integer off `σ_p`, or
half-integer when straddled across an eigenvalue), real `evans_value`, parity
consistency `sign(D(λ)) == (−1)^{I_hom}`, Lagrangian and orthogonality defects,
optional angle path `(x_grid, angles_path)`, and monotonicity verdict.

```jldoctest
julia> using MaslovEvans

julia> r = maslov_index(poschl_teller_system(2), 0.5; L = 10.0, steps = 200);

julia> r isa MaslovResult && r.maslov_index == 2.0
true
```
"""
struct MaslovResult{T<:AbstractFloat}
    lambda::T
    maslov_index::Float64
    evans_value::T
    method::Symbol
    parity_ok::Bool
    lagrangian_defect::T
    orthogonality_defect::T
    straddled::Bool
    eigenvalue_multiplicity::Int
    x_grid::Vector{T}
    angles_path::Vector{T}
    monotonicity::Union{Nothing, MonotonicityVerdict{T}}
end

Base.show(io::IO, r::MaslovResult) =
    print(io, "MaslovResult(λ = ", r.lambda, ", I_hom = ", r.maslov_index,
          ", D = ", r.evans_value, ", method = :", r.method,
          ", parity_ok = ", r.parity_ok, ")")

"""
    PeriodicMaslovResult{T<:AbstractFloat}

Structured result of the periodic exterior-algebra power method of
[Chardard et al. (2006)](@cite:Chardard2006) and
[Chardard (2009)](@cite:Chardard2009a), Section 2.3.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [-1.0 0.0; 0.0 1.0]; period = 2.0);

julia> periodic_maslov_index(s, 0.0; steps_per_period = 20) isa PeriodicMaslovResult
true
```
"""
struct PeriodicMaslovResult{T<:AbstractFloat}
    lambda::T
    maslov_index::Int
    period::T
    iterations::Int
    converged::Bool
    hyperbolic::Bool
    growth_multiplier::T
    collinearity_residual::T
    lagrangian_defect::T
    angles_path::Vector{T}
    x_grid::Vector{T}
end

Base.show(io::IO, r::PeriodicMaslovResult) =
    print(io, "PeriodicMaslovResult(λ = ", r.lambda, ", I_per = ", r.maslov_index,
          ", hyperbolic = ", r.hyperbolic, ", iterations = ", r.iterations, ")")

"""
    FrontMaslovResult{T<:AbstractFloat}

Structured result of Souriau subangle and conjugate-point tracking along a
possibly non-closed path of Lagrangian planes (fronts, hydraulic falls, bores,
dark solitons, or pulses) following [Chardard (2009)](@cite:Chardard2009a),
Section 2.4.4, and [Chardard et al. (2011)](@cite:Chardard2011a), Section 10.

```jldoctest
julia> using MaslovEvans

julia> s = HamiltonianSpatialSystem(1, (x, λ) -> [-2.0 - tanh(x) 0.0; 0.0 1.0]);

julia> front_maslov_index(s, 0.0; L = 4.0, steps = 40) isa FrontMaslovResult
true
```
"""
struct FrontMaslovResult{T<:AbstractFloat}
    lambda::T
    maslov_index::Float64
    conjugate_points::Vector{SubangleCrossing{T}}
    x_grid::Vector{T}
    subangle_paths::Matrix{T}
    total_angle_path::Vector{T}
    evans_value::T
    lagrangian_defect::T
end

Base.show(io::IO, r::FrontMaslovResult) =
    print(io, "FrontMaslovResult(λ = ", r.lambda, ", I = ", r.maslov_index,
          ", conjugate_points = ", length(r.conjugate_points), ")")

"""
    EvansEvaluation{T<:AbstractFloat}

Structured result of evaluating a complex or real Evans function `D(λ)` at a
single spectral parameter `λ ∈ ℂ \\ σ_ess` via compound-matrix, symplectified
Gram-determinant, or Humpherys–Zumbrun continuous-orthogonalization shooting.

```jldoctest
julia> using MaslovEvans

julia> s = GeneralSpatialSystem(2, (x, z) -> [1 z; 0 -1]);

julia> evans_function(s, 0.2; steps = 10) isa EvansEvaluation
true
```
"""
struct EvansEvaluation{T<:AbstractFloat}
    lambda::Complex{T}
    value::Complex{T}
    log_scale::Complex{T}
    method::Symbol
    k_unstable::Int
    k_stable::Int
    stiefel_defect::T
    symplectic_defect::T
    converged::Bool
end

Base.show(io::IO, r::EvansEvaluation) =
    print(io, "EvansEvaluation(λ = ", r.lambda, ", D = ", r.value,
          ", method = :", r.method, ", stiefel_defect = ", r.stiefel_defect, ")")

"""
    KatoBasisPath{T<:AbstractFloat}

Analytically continued asymptotic subspace bases and spectral eigenprojections
along a discrete parameter contour `λ_1, …, λ_N` computed via Kato's ODE
`r_j′ = [P′, P] r_j` following [Kato (1995)](@cite:Kato1995), Section II.4.2,
and [Humpherys and Zumbrun (2006)](@cite:Humpherys2006a), Section 2.2.

```jldoctest
julia> using MaslovEvans

julia> kato_track_subspace(z -> [1 z; 0 -1], [0.0, 0.2]) isa KatoBasisPath
true
```
"""
struct KatoBasisPath{T<:AbstractFloat}
    lambdas::Vector{Complex{T}}
    right_bases::Vector{Matrix{Complex{T}}}
    left_bases::Vector{Matrix{Complex{T}}}
    projections::Vector{Matrix{Complex{T}}}
    gamma_factors::Vector{Complex{T}}
    analytic_defect::T
    side::Symbol
end

Base.show(io::IO, p::KatoBasisPath) =
    print(io, "KatoBasisPath(side = :", p.side, ", nodes = ", length(p.lambdas),
          ", analytic_defect = ", p.analytic_defect, ")")

"""
    WindingResult{T<:AbstractFloat}

Result of evaluating the argument-principle winding number of an analytic Evans
function around a closed contour `Γ ⊂ ℂ \\ σ_ess`.

```jldoctest
julia> using MaslovEvans

julia> s = GeneralSpatialSystem(2, (x, z) -> [1 0; 0 -1]);

julia> evans_contour(s, circle_contour(0, 1; n_points = 8); steps = 4) isa WindingResult
true
```
"""
struct WindingResult{T<:AbstractFloat}
    winding_number::Int
    raw_winding::T
    contour::Vector{Complex{T}}
    evans_values::Vector{Complex{T}}
    min_modulus::T
    max_phase_jump::T
    refinements::Int
    reliable::Bool
    method::Symbol
end

Base.show(io::IO, r::WindingResult) =
    print(io, "WindingResult(W = ", r.winding_number, ", nodes = ", length(r.contour),
          ", max_phase_jump = ", r.max_phase_jump, ", reliable = ", r.reliable, ")")

"""
    EvansRootResult{T<:AbstractFloat}

Result of polishing an isolated eigenvalue `D(λ_*) = 0` by secant or complex
Muller iteration in generic floating-point precision.

```jldoctest
julia> using MaslovEvans

julia> r = only(evans_zeros(poschl_teller_system(1), 0.05; evans_method = :compound, steps = 200));

julia> r isa EvansRootResult && r.converged
true
```
"""
struct EvansRootResult{T<:AbstractFloat}
    root::Complex{T}
    evans_value::Complex{T}
    multiplicity::Int
    iterations::Int
    converged::Bool
    method::Symbol
    precision_type::DataType
end

Base.show(io::IO, r::EvansRootResult) =
    print(io, "EvansRootResult(λ = ", r.root, ", |D| = ", abs(r.evans_value),
          ", mult = ", r.multiplicity, ", converged = ", r.converged, ")")

"""
    TransversalityResult{T<:AbstractFloat}

Lazutkin–Treschev homoclinic transversality invariant `T(û)`, Evans slope
`D′(0) = −T(û) ∫ ⟨û_x, M û_x⟩ dx`, and Souriau Maslov-parity verification
`(−1)^{I_hom(û) − 1/2} = sign(T(û))` following
[Chardard and Bridges (2015)](@cite:Chardard2015), Theorems 6.4 and 11.1.

```jldoctest
julia> using MaslovEvans

julia> t(x) = -2sech(x)^2 .* [tanh(x), tanh(x), 1 - 3tanh(x)^2, 1 - 3tanh(x)^2];

julia> lazutkin_treschev(coupled_rd_system([1.0]), t; maslov_at_zero = 2.5) isa TransversalityResult
true
```
"""
struct TransversalityResult{T<:AbstractFloat}
    invariant_T::T
    sign_T::Int
    is_transverse::Bool
    evans_slope_D0::T
    norm_integral::T
    maslov_at_zero::Float64
    parity_consistent::Bool
    x_invariance_defect::T
end

Base.show(io::IO, r::TransversalityResult) =
    print(io, "TransversalityResult(T = ", r.invariant_T, ", is_transverse = ", r.is_transverse,
          ", D′(0) = ", r.evans_slope_D0, ", parity_consistent = ", r.parity_consistent, ")")

"""
    HomoclinicBifurcationEvent{T<:AbstractFloat}

Detected homoclinic coalescence or symmetry-breaking pitchfork bifurcation
along a one-parameter wave family where `T(û)` changes sign and the Maslov
index jumps by `±1` ([Chardard (2009)](@cite:Chardard2009a), Section 3.5.2).

```jldoctest
julia> using MaslovEvans

julia> only(detect_homoclinic_bifurcation([0.0, 2.0], [-1.0, 1.0], [1.5, 2.5])) isa HomoclinicBifurcationEvent
true
```
"""
struct HomoclinicBifurcationEvent{T<:AbstractFloat}
    param_bracket::Tuple{T, T}
    param_estimate::T
    delta_maslov::Float64
    T_left::T
    T_right::T
    kind::Symbol
end

Base.show(io::IO, e::HomoclinicBifurcationEvent) =
    print(io, "HomoclinicBifurcationEvent(:", e.kind, ", p ≈ ", e.param_estimate,
          ", ΔI_hom = ", e.delta_maslov, ")")

"""
    KreinIndexVerdict{T<:AbstractFloat}

Result of the Kapitula–Kevrekidis–Sandstede Hamiltonian–Krein instability index
`K_Ham = k_r + 2 k_c + 2 k_i⁻ = n(L) − n(D)` following
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Theorem 7.1.5.

```jldoctest
julia> using MaslovEvans

julia> hamiltonian_krein_index(2, -1.0) isa KreinIndexVerdict
true
```
"""
struct KreinIndexVerdict{T<:AbstractFloat}
    n_negative_L::Int
    n_negative_D::Int
    k_ham::Int
    k_real_lower::Int
    k_real_upper::Int
    is_odd_unstable::Bool
    k_real::Union{Nothing, Int}
    k_complex::Union{Nothing, Int}
    k_imag_negative::Union{Nothing, Int}
    identity_satisfied::Union{Nothing, Bool}
    hessian_eigenvalues::Vector{T}
    classification::Symbol
    summary::String
end

Base.show(io::IO, v::KreinIndexVerdict) =
    print(io, "KreinIndexVerdict(K_Ham = ", v.k_ham, ", n(L) = ", v.n_negative_L,
          ", n(D) = ", v.n_negative_D, ", :", v.classification, ")")

"""
    EdgeBifurcationResult{T<:AbstractFloat}

Result of Kapitula–Sandstede edge-bifurcation Evans continuation in the
uniformizing branch-point coordinate `γ = √(λ − λ_branch)` following
[Kapitula and Sandstede (2002)](@cite:Kapitula2002) and
[Kapitula and Promislow (2013)](@cite:Kapitula2013), Sections 9.5 and 10.4.

```jldoctest
julia> using MaslovEvans

julia> r = edge_bifurcation_analysis(identity, 1.0; eps_values = [0.1], branch_sign = -1, evans_eval = (g, e) -> 3g - e);

julia> r isa EdgeBifurcationResult && r.is_genuine_eigenvalue == [true]
true
```
"""
struct EdgeBifurcationResult{T<:AbstractFloat}
    branch_point::Complex{T}
    eps_values::Vector{T}
    gamma_roots::Vector{Complex{T}}
    emerged_eigenvalues::Vector{Complex{T}}
    is_genuine_eigenvalue::Vector{Bool}
    evans_at_branch::Complex{T}
    dE_dgamma::Complex{T}
    dE_deps::Complex{T}
    predicted_slope::Complex{T}
    summary::String
end

Base.show(io::IO, r::EdgeBifurcationResult) =
    print(io, "EdgeBifurcationResult(λ_branch = ", r.branch_point,
          ", emerged = ", count(r.is_genuine_eigenvalue), "/", length(r.eps_values), ")")

"""
    MultiPulseDiagnosis{T<:AbstractFloat}

Combinatorial Maslov classification `I_hom(φ, 0) − 1/2 = n_even + 2 n_odd + 1`
and Gorshkov–Ostrovsky interaction-potential stability prediction for an
`m`-pulse solitary wave following [Chardard et al. (2009)](@cite:Chardard2009)
and [Chardard (2009)](@cite:Chardard2009a), Section 3.5.

```jldoctest
julia> using MaslovEvans

julia> gorshkov_ostrovsky_interaction(sech, -12:0.2:12, [0.0]) isa MultiPulseDiagnosis
true
```
"""
struct MultiPulseDiagnosis{T<:AbstractFloat}
    pulse_separations::Vector{Int}
    n_pulses::Int
    n_even::Int
    n_odd::Int
    morse_index::Int
    maslov_at_zero::Float64
    predicted_real_unstable::Int
    interaction_potential::Vector{T}
    interaction_curvature::Vector{T}
    effective_mass::T
    subharmonic_unstable::Vector{Bool}
end

Base.show(io::IO, d::MultiPulseDiagnosis) =
    print(io, "MultiPulseDiagnosis(", d.n_pulses, "(", join(d.pulse_separations, ","),
          "), #L⁻ = ", d.morse_index, ", I_hom(0) = ", d.maslov_at_zero, ")")

"""
    ForcedKdVResult{T<:AbstractFloat}

Stability diagnosis for forced-KdV two-bump table-top stationary flows
following [Chardard et al. (2011)](@cite:Chardard2011), Section 6.

```jldoctest
julia> using MaslovEvans

julia> forced_kdv_critical_lengths(1.2, -0.3, 1; steps = 200) isa ForcedKdVResult
true
```
"""
struct ForcedKdVResult{T<:AbstractFloat}
    F::T
    beta::T
    L::T
    n_plus::Int
    critical_lengths::Vector{T}
    asymptotic_spacing::T
    odd_unstable::Bool
    classification::Symbol
end

Base.show(io::IO, r::ForcedKdVResult) =
    print(io, "ForcedKdVResult(F = ", r.F, ", β = ", r.beta, ", L = ", r.L,
          ", n⁺ = ", r.n_plus, ", :", r.classification, ")")

"""
    SturmLiouvilleResult{T<:AbstractFloat}

Result of Sturm–Liouville shooting on a compact interval with separated
boundary conditions as in [Chardard (2009)](@cite:Chardard2009a), Appendix G.
The default method uses sixth-order extrapolated ortho-symplectic midpoint QR shooting.

```jldoctest
julia> using MaslovEvans

julia> v = [0.0; 1.0;;];

julia> p = SturmLiouvilleProblem(1, (x, z) -> [z 0.0; 0.0 1.0], 0.0, 1.0, v, v);

julia> sturm_liouville_eigenvalues(p, 0.0, 11.0; n_scan = 8, steps = 80) isa SturmLiouvilleResult
true
```
"""
struct SturmLiouvilleResult{T<:AbstractFloat}
    eigenvalues::Vector{T}
    evans_residuals::Vector{T}
    maslov_indices::Vector{Int}
    converged::Bool
end

Base.show(io::IO, r::SturmLiouvilleResult) =
    print(io, "SturmLiouvilleResult(found = ", length(r.eigenvalues),
          ", converged = ", r.converged, ")")
