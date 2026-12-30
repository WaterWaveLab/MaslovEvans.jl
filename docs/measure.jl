# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Rebuild the manual's numbers from the same runs as the plotted data.
using MaslovEvans
using DoubleFloats: Double64
using LinearAlgebra
using Printf

const data_dir = joinpath(@__DIR__, "data")

# Each group of columns has its own abscissa. Leave unused cells empty when
# two panels have different numbers of samples. No downsampling occurs here.
function write_columns(stem; columns...)
    mkpath(data_dir)
    open(joinpath(data_dir, stem * ".csv"), "w") do io
        println(io, join(keys(columns), ','))
        for i in 1:maximum(length, values(columns))
            println(io, join((i <= length(c) ? c[i] : "" for c in values(columns)), ','))
        end
    end
end

# These tables contain finite real numbers, plain strings and ordered rows.
json(x::Real) = isfinite(x) ? string(x) : error("Nonfinite measurement")
json(x::AbstractString) = repr(x)
json(x::Union{Tuple,AbstractVector}) = "[" * join(json.(x), ", ") * "]"
function json(x::NamedTuple)
    fields = (json(string(k)) * ": " * json(v) for (k,v) in pairs(x))
    return "{\n" * join(fields, ",\n") * "\n}"
end
sci(x) = @sprintf("%.3e", x)

# Chardard, Dias and Bridges (2011), Section 8. Both methods use the
# same RK4 grid and the same far-field normalization on the first branch.
function measure_kdv7()
    sys = kdv7_system(:sech6_sech4)
    λ = collect(-0.35:0.0025:0.125)
    opts = (; L = 90.0, steps = 1200, integrator = :rk4)
    ext = [maslov_index(sys, z; method = :exterior, opts...) for z in λ]
    qr = [maslov_index(sys, z; method = :qr, opts...) for z in λ]
    idx = getproperty.(ext, :maslov_index)
    @assert idx == getproperty.(qr, :maslov_index)
    @assert idx[findfirst(iszero, λ)] == 1.5
    a, b = getproperty.(ext, :evans_value), getproperty.(qr, :evans_value)
    δ = abs.(a - b)
    @assert maximum(δ) < 1e-5
    write_columns("hero_kdv7"; lambda = λ, maslov = idx,
                  evans_exterior = a, evans_qr = b, abs_difference = δ)
    return maximum(δ)
end

# The Kato basis is transported along the entire circle. Keep both complex
# coordinates so the reader can recompute the winding without a plot.
function boussinesq_circle(s)
    sys = good_boussinesq_system(s)
    circle = circle_contour(0.16, 0.05; n_points = 124)
    w = evans_contour(sys, circle; method = :continuous_orth, variant = :polar,
                      kato = true, L = 16.0, steps = 512)
    @assert w.reliable && w.contour == circle && w.min_modulus > 0
    return w
end

function measure_boussinesq()
    sys = good_boussinesq_system(0.4)
    r = only(evans_zeros(sys, 0.155; method = :secant, L = 16.0, steps = 512,
                         evans_method = :continuous_orth, variant = :polar))
    @assert r.converged && abs(r.root - 0.1558845) < 2e-6
    w = boussinesq_circle(0.4)
    @assert w.winding_number == 1
    write_columns("hero_boussinesq"; theta = range(0, 2π; length = length(w.contour)),
                  lambda_re = real.(w.contour), lambda_im = imag.(w.contour),
                  evans_re = real.(w.evans_values), evans_im = imag.(w.evans_values))
    return real(r.root), w.winding_number
end

# The canonical Hamiltonian diag(1,2,-1,-2) has σ₊ = 3. In the ordered
# basis 12,13,14,23,24,34 perturb e₁∧e₂ off both invariant manifolds.
function measure_attraction()
    B = Diagonal([1.0, 2.0, -1.0, -2.0])
    σ = 3.0
    A = compound_matrix(B, 2) - σ*I
    u = [1.0, 0.12, 0.08, -0.03, 0.06, 0.1]
    i1(v) = 2(v[1]*v[6] - v[2]*v[5] + v[3]*v[4])
    i2(v) = -v[2] - v[5]
    x = 0:0.005:3
    Y = zeros(length(u), length(x))
    for j in eachindex(x)
        Y[:, j] = u
        h = step(x)
        a = A*u
        b = A*(u + h/2*a)
        c = A*(u + h/2*b)
        d = A*(u + h*c)
        u += (h/6)*(a + 2b + 2c + d)
    end
    first_form = i1.(eachcol(Y)) ./ i1(Y[:, 1])
    second_form = i2.(eachcol(Y)) ./ i2(Y[:, 1])
    @assert maximum(abs, first_form .* exp.(2σ*x) .- 1) < 2e-7
    @assert maximum(abs, second_form .* exp.(σ*x) .- 1) < 1e-8
    n = 1:10
    write_columns("lambda2_attractivity"; x, scaled_x = σ*x, i1 = first_form,
                  i2 = second_form, dimension = 2n,
                  exterior_size = binomial.(2n, n), qr_size = 2 .* n.^2)
end

# Record the accepted frames of the very same propagator as maslov_evans_qr.
# The positive-diagonal QR only changes basis inside the advanced plane.
function drift(sys, scheme, n)
    λ = -0.05
    B = MaslovEvans.hamiltonian_B_minus(sys, λ)
    Q = split_asymptotic_subspaces(B).U_real
    x = range(-90.0, 90.0; length = n+1)
    advance = MaslovEvans._maslov_advance(sys, λ, Q, first(x), nothing, 0.0, scheme)
    α = [lagrangian_defect(Q)]
    for j in 1:n
        Q, _ = advance(Q, x[j], step(x))
        push!(α, lagrangian_defect(Q))
    end
    return x, α
end

function measure_qr()
    s = kdv7_system()
    x, mid = drift(s, :midpoint, 600)
    _, coarse = drift(s, :rk4, 600)
    xf, fine = drift(s, :rk4, 1200)
    @assert maximum(mid) < 1e-12 < maximum(fine) < maximum(coarse)
    ns = 2:6
    weights = [collect(range(0.3, 1.3; length = n)) for n in ns]
    exact = [count(>(0.15), coupled_rd_eigenvalues(w)) for w in weights]
    qr = [maslov_evans_qr(coupled_rd_system(w), 0.15; L = 10, steps = 600)
          for w in weights]
    idx = getproperty.(qr, :maslov_index)
    @assert idx == exact
    write_columns("qr_symplectic_drift"; x, midpoint = mid, rk4 = coarse,
                  x_fine = xf, rk4_fine = fine, dimension = 2ns, exact, maslov = idx)
    return maximum(mid), last(idx)
end

# The scalar v block is the restriction of the six-dimensional pencil
# to coordinates 2 and 5 in Chardard, Dias and Bridges (2011), Section 6.
function measure_lwsw()
    s6 = lwsw_system(1.0, 0.2)
    s4 = lwsw_system(1.0, 0.2; dim = 4)
    v = [2, 5]
    s2 = HamiltonianSpatialSystem(1, (x,z) -> s6.C(x,z)[v,v];
                                 C_minus = z -> s6.C_minus(z)[v,v])
    λ = collect(-1.3:0.01:0.35)
    sweep(s) = [maslov_index(s, z; L = 30.0, steps = 900) for z in λ]
    a, b, c = sweep(s2), sweep(s4), sweep(s6)
    index(r) = getproperty.(r, :maslov_index)
    @assert index(a) + index(b) == index(c)

    # A uniform mesh misses the first reversal just above the left edge.
    nm = lwsw_system(1.0, 0.21; dim = 4, monotone = false)
    @assert !check_monotonicity(nm, [-1.0, 0.0, 1.0], 0.0).exact_count_valid
    μ = vcat(collect(-0.9999:0.0001:-0.9951), collect(-0.995:0.005:0.41))
    # Require several tail decay lengths even for the slow mode √(1+λ).
    d = map(μ) do z
        radius = max(34.0, 6/sqrt(1+z))
        maslov_index(nm, z; L = radius, steps = ceil(Int, 30radius),
                     straddle = iszero(z))
    end
    f = getproperty.(d, :evans_value)
    zeros = findall(<(0), f[1:end-1] .* f[2:end])
    @assert length(zeros) == 5 && sum(abs, diff(index(d))) == 5
    write_columns("lwsw_monotone_vs_nonmonotone"; lambda = λ,
                  index_2d = index(a), index_4d = index(b), index_6d = index(c),
                  evans_6d = getproperty.(c, :evans_value), lambda_indefinite = μ,
                  index_indefinite = index(d), evans_indefinite = f)
    return length(zeros)
end

# Use the physical elliptic period 2K(m) at every point. The limiting
# solitary wave has potential 4 - 12 sech²(x), with one level below -1/2.
function measure_periodic()
    ms = [0.65, 0.68, 0.72, 0.78, 0.85, 0.9, 0.95, 0.98, 0.995, 0.999, 0.9999]
    family = kdv_cnoidal_system.(ms)
    power(s, j) = periodic_maslov_index(s, -0.5; method = :exterior,
                          steps_per_period = 300, max_periods = j, tol = 1e-12)
    runs = [power(s, 60) for s in family]
    @assert all(r -> r.converged && r.hyperbolic, runs)
    hom = maslov_index(poschl_teller_system(3; c = 2.0), -0.5).maslov_index
    @assert last(runs).maslov_index == hom == 1
    iterations = 1:first(runs).iterations
    residual = [power(first(family), j).collinearity_residual for j in iterations]
    ratio = abs(first(runs).growth_multiplier)^(-2)
    @assert isapprox(residual[end]/residual[end-1], ratio; rtol = 0.02)

    # Two offset, tilted wells give a diagonal front with unequal endstates.
    # Use the stable plane at +∞ as the reference for both subangles.
    block(a, b) = Diagonal([a, b, 1.0, 1.0])
    front = HamiltonianSpatialSystem(2, (x,z) ->
        block(z-1 + 6sech(x+1)^2 - tanh(x)/4, z-1 + 2sech(x-1)^2 + tanh(x)/4);
        C_minus = z -> block(z-0.75, z-1.25), C_plus = z -> block(z-1.25, z-0.75))
    r = front_maslov_index(front, 0.5; L = 12, steps = 960)
    pts = r.conjugate_points
    @assert length(pts) == r.maslov_index == 3 && all(p -> p.sign == 1, pts)
    write_columns("periodic_fronts"; iterations, residual,
                  power_ratio = fill(ratio, length(iterations)), m = ms,
                  period = getproperty.(runs, :period), periodic = getproperty.(runs, :maslov_index),
                  solitary = fill(hom, length(ms)), x = r.x_grid,
                  turns_1 = r.subangle_paths[1, :]/(2π), turns_2 = r.subangle_paths[2, :]/(2π),
                  crossing_x = getproperty.(pts, :x))
    return ratio, length(pts)
end

# The exact incoming modes of the integrated Burgers shock are
# sech(x/2) exp(±μx). Divide the boundary data by the far-field exponent
# already removed by the numerical Evans solver. This eliminates truncation
# error, so mesh refinement reveals both time-stepping error and roundoff.
function burgers_errors(T, steps)
    z = T(1)/5
    μ = sqrt(T(1)/4 + z)
    L = T(2)
    a = 2/(1 + exp(-L))
    b = a*(μ + tanh(L/2)/2)
    sys = viscous_burgers_shock_system(one(T), -one(T))
    exact = burgers_shock_evans_exact(z)
    vals = [evans_continuous_orth(sys, z; L, steps = n, integrator = :dp54,
            left_init = [a; b;;], right_init = [a; -b;;]).value for n in steps]
    # Cancel the leading fifth-order error between nested meshes. Subtract
    # the reference in the working precision before exporting small errors.
    raw = abs.(vals .- exact)
    extrap = vals[2:end] + diff(vals)/31
    err = abs.(extrap .- exact)
    @assert minimum(err) < 1e-12 && last(raw) < 1e-11
    return Float64.(raw), Float64.(err)
end

function measure_evans()
    λ = 0.01:0.0025:0.21
    function scan(s)
        local a, b
        sys = good_boussinesq_system(s)
        opts = (; L = 16, steps = 512, integrator = :dp54)
        a = [evans_compound(sys, z; opts...).value for z in λ]
        b = [evans_continuous_orth(sys, z; opts...).value for z in λ]
        @assert maximum(abs, imag.(a)) < 1e-10 && maximum(abs, imag.(b)) < 1e-10
        @assert maximum(abs, a - b) < 1e-10
        return real.(a), real.(b)
    end
    a, b = scan(0.4)
    c, d = scan(0.6)
    @assert first(a) < 0 < last(a) && all(>(0), c)
    steps = 2 .^ (4:10)
    f, ef = burgers_errors(Float64, steps)
    g, eg = burgers_errors(Double64, steps)
    h, eh = setprecision(BigFloat, 192) do
        burgers_errors(BigFloat, steps)
    end
    write_columns("boussinesq_burgers_evans"; lambda = λ, compound_04 = a, drury_04 = b,
                  compound_06 = c, drury_06 = d, steps, raw_float64 = f, raw_double64 = g,
                  raw_bigfloat = h, fine_steps = steps[2:end], float64 = ef,
                  double64 = eg, bigfloat = eh)
    return maximum(abs, a-b), maximum(abs, c-d), minimum(ef), minimum(eg), minimum(eh)
end

# Chardard and Bridges (2015), equations (6.6) and (7.2), use different
# incoming amplitudes. Restore the polynomial modes for the comparison.
function rd_sample(p)
    function tangent(x)
        t = tanh(x)
        -2sech(x)^2 .* [t, t, 1-3t^2, 1-3t^2]
    end
    sys = coupled_rd_system([p])
    idx = maslov_index(sys, 0.0; L = 14.0, steps = 600).maslov_index
    r = lazutkin_treschev(sys, tangent; maslov_at_zero = idx)
    μ = sqrt(4 + 2p)
    numerical = 2048μ * ((μ+1)*(μ+2)*(μ+3)/15)^2 * r.invariant_T
    exact = coupled_rd_transversality_exact(p)
    @assert isapprox(numerical, exact; atol = 1e-7, rtol = 1e-6)
    @assert iszero(exact) ? !r.is_transverse : r.parity_consistent
    return exact, numerical, idx, r.sign_T
end

# Record the Fourier residual of every attempted resolution. An insufficient
# mode budget is an expected outcome, with the measured residual in diagnostic.
function kawahara_residual(n)
    try
        f = kawahara_multipulse_profile(Double64(-1.5), [1,2]; L = 45, N = n)
        return Float64(f.residual)
    catch err
        err isa MaslovEvansError && err.reason === :underresolved || rethrow()
        return Float64(err.diagnostic)
    end
end

function measure_transversality()
    p = collect(-1.9:0.05:3.0)
    samples = rd_sample.(p)
    x = -28:0.1:28
    single = kawahara_solitary_profile(-1.5; L = 35, N = 512)
    single_sys = kawahara_hamiltonian_system(-1.5; profile = single)
    single_idx = maslov_index(single_sys, 0.0; L = 28, steps = 700).maslov_index
    @assert single_idx == 1.5
    waves = map(([1], [2], [1,2])) do codes
        f = kawahara_multipulse_profile(-1.5, codes; L = 45, N = 1024)
        sys = kawahara_hamiltonian_system(-1.5; profile = f)
        idx = maslov_index(sys, 0.0; L = 35, steps = 900).maslov_index
        @assert idx == multipulse_maslov_formula(codes).maslov_at_zero
        return f.(x), idx
    end
    N = [128, 160, 192, 224, 256, 320, 384, 432, 464, 512]
    residual = kawahara_residual.(N)
    @assert last(residual) < 1e-28
    write_columns("transversality_multipulse"; p, exact = first.(samples),
                  numerical = getindex.(samples, 2), rd_index = getindex.(samples, 3),
                  parity = last.(samples), x, wave_1 = single.(x), index_1 = [single_idx],
                  wave_21 = waves[1][1], wave_22 = waves[2][1],
                  wave_312 = waves[3][1], index_21 = [waves[1][2]], index_22 = [waves[2][2]],
                  index_312 = [waves[3][2]], N, residual)
    return samples[findfirst(==(1.0), p)], last.(waves), last(residual)
end

function measure_edge()
    e = collect(-0.3:0.005:0.3)
    family(t) = perturbed_nls_edge_system(1.0, t)
    r = edge_bifurcation_analysis(family, 1.0; branch_sign = -1, eps_values = e)
    γ = (sqrt.(9 .+ 4e) .- 3)/2
    @assert maximum(abs, r.gamma_roots - γ) < 1e-8
    @assert r.is_genuine_eigenvalue == (e .> 0)
    @assert abs(r.predicted_slope - 1/3) < 1e-8
    table = [2.36823, 3.65133, 5.04097, 6.46378, 7.89555,
             9.32896, 10.7628, 12.1967, 13.6306, 15.0646]
    flow = forced_kdv_critical_lengths(1.2, -0.3, 10; tol = 1e-10)
    ls = flow.critical_lengths
    @assert findall(>(5e-5), abs.(ls - table)) == [4]
    @assert round(ls[4]; digits = 5) == 6.46404
    @assert abs(last(diff(ls)) - flow.asymptotic_spacing) < 1e-6
    write_columns("krein_edge_fkdv"; epsilon = e, gamma = real.(r.gamma_roots),
                  gamma_exact = γ, lambda = real.(r.emerged_eigenvalues),
                  bound = Int.(r.is_genuine_eigenvalue), k = 1:10, critical = ls,
                  printed = table, spacing = fill(flow.asymptotic_spacing, 10))
    zero_mode = maslov_index(poschl_teller_system(2), 0.0)
    n = Int(zero_mode.maslov_index - 0.5)
    indices = [hamiltonian_krein_index(n, d).k_ham for d in (-2.0, 2.0)]
    @assert indices == [0, 1]
    return indices, real(r.predicted_slope), ls, table
end

function measure_manual()
    BLAS.set_num_threads(1)
    println("Measuring the KdV7 and good Boussinesq spectra")
    diff = measure_kdv7()
    root, winding = measure_boussinesq()
    println("Checking exterior invariants, QR, periodic waves and fronts")
    measure_attraction()
    defect, ring = measure_qr()
    zeros = measure_lwsw()
    ratio, crossings = measure_periodic()
    println("Comparing Evans solvers and pulse orientations")
    slow, fast, f, d, b = measure_evans()
    rd, pulses, residual = measure_transversality()
    krein, slope, lengths, printed = measure_edge()
    # Each column uses one unit and one rounding rule. Scientific notation
    # strings retain their significant digits in both documentation editions.
    numbers = (
        heroKdv7Diff = (value = sci(diff), digits = 0),
        heroBoussinesqRoot = (value = root, digits = 6),
        heroBoussinesqWinding = (value = winding, digits = 0),
        symplecticBenchmarks = (
            header = ("System", "Observable", "Measured"),
            digits = (0, 0, 0),
            rows = (("KdV7", "Largest Evans difference", sci(diff)),
                    ("KdV7", "Peak midpoint defect", sci(defect)),
                    ("Ring, 12D", "Index at 0.15", ring),
                    ("Indefinite LW–SW", "Sign changes", zeros),
                    ("Cnoidal wave", "Power ratio", @sprintf("%.6f", ratio)),
                    ("Tilted wells", "Conjugate points", crossings))),
        evansBenchmarks = (
            header = ("System", "Comparison", "Absolute error"),
            digits = (0, 0, 0),
            rows = (("Boussinesq, s = 0.4", "Peak solver difference", sci(slow)),
                    ("Boussinesq, s = 0.6", "Peak solver difference", sci(fast)),
                    ("Burgers", "Best Float64", sci(f)),
                    ("Burgers", "Best Double64", sci(d)),
                    ("Burgers", "Best BigFloat", sci(b)))),
        transversalityBenchmarks = (
            header = ("Wave", "Observable", "Predicted", "Measured"),
            digits = (0, 0, 7, 7),
            rows = (("Pair, p = 1", "Transversality", rd[1], rd[2]),
                    ("Pair, p = 1", "Maslov index", "2.5", string(rd[3])),
                    ("Kawahara 2(1)", "Maslov index", "3.5", string(pulses[1])),
                    ("Kawahara 2(2)", "Maslov index", "2.5", string(pulses[2])),
                    ("Kawahara 3(1,2)", "Maslov index", "4.5", string(pulses[3])),
                    ("Kawahara 3(1,2)", "Fourier residual", "Below 1e-28", sci(residual)))),
        kreinEdgeFkdvBenchmarks = (
            header = ("Observable", "Reference", "Measured"),
            digits = (0, 6, 6),
            rows = (("Index for D = -2", "0", string(first(krein))),
                    ("Index for D = 2", "1", string(last(krein))),
                    ("Edge slope", "1/3", slope),
                    (("Half-spacing $i", string(printed[i]), lengths[i]) for i in (1, 4, 10))...)))
    open(joinpath(@__DIR__, "numbers.json"), "w") do io
        println(io, json(numbers))
    end
    println("Measured KdV7 difference ", diff, ", Boussinesq root ", root,
            ", winding ", winding, " and fourth critical length ", lengths[4])
end

if abspath(PROGRAM_FILE) == @__FILE__
    measure_manual()
end
