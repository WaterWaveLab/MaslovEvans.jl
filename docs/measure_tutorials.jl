# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The manual runs first in "make measure". Reuse its measured samples so
# the plots, animated sweeps and downloadable records share the same data.
include("measure.jl")

function read_columns(key)
    rows = readlines(joinpath(data_dir, key * ".csv"))
    labels = Tuple(Symbol.(split(first(rows), ',')))
    columns = [Float64[] for _ in labels]
    for row in Iterators.drop(rows, 1)
        fields = split(row, ','; keepempty = true)
        @assert length(fields) == length(labels)
        for (col, field) in zip(columns, fields)
            isempty(field) || push!(col, parse(Float64, field))
        end
    end
    return NamedTuple{labels}(Tuple(columns))
end

function tutorial_morse()
    s = poschl_teller_system(3; c = 2.0)
    turn = maslov_evans_exterior(s, 1.5; L = 12, steps = 960, store_path = true)
    λ = -6:0.05:3.5
    idx = [maslov_index(s, z; L = 12, steps = 600).maslov_index for z in λ]
    @assert turn.maslov_index == 2 && extrema(idx) == (0, 3)
    mixed = read_columns("lwsw_monotone_vs_nonmonotone")
    write_columns("tut1_maslov_morse"; x = turn.x_grid, angle = turn.angles_path,
                  lambda_well = λ, index_well = idx,
                  lambda_mixed = mixed.lambda_indefinite,
                  index_mixed = mixed.index_indefinite)
end

function tutorial_qr()
    qr = read_columns("qr_symplectic_drift")
    front = read_columns("periodic_fronts")
    write_columns("tut2_qr_fronts"; x = qr.x, midpoint = qr.midpoint, rk4 = qr.rk4,
                  x_front = front.x, turns_1 = front.turns_1, turns_2 = front.turns_2,
                  crossing_x = front.crossing_x)
end

function tutorial_kato()
    slow = read_columns("hero_boussinesq")
    fast = boussinesq_circle(0.6)
    @assert fast.winding_number == 0
    @assert fast.contour == complex.(slow.lambda_re, slow.lambda_im)
    write_columns("tut3_boussinesq_kato"; theta = slow.theta,
                  lambda_re = slow.lambda_re, lambda_im = slow.lambda_im,
                  slow_re = slow.evans_re, slow_im = slow.evans_im,
                  fast_re = real.(fast.evans_values), fast_im = imag.(fast.evans_values))
end

function tutorial_pulses()
    r = read_columns("transversality_multipulse")
    write_columns("tut4_multipulse_lt"; p = r.p, transversality = r.numerical,
                  maslov = r.rd_index, parity = r.parity, x = r.x,
                  wave = r.wave_312, pulse_index = r.index_312)
end

# The two parameters vary independently. Include every profile as a column,
# paired by frame number with its half-spacing and rotation count.
function tutorial_edge()
    r = read_columns("krein_edge_fkdv")
    L = range(1.5, 15.8; length = 32)
    n = [forced_kdv_rotation_count(1.2, -0.3, l) for l in L]
    @assert n == [count(<(l), r.critical) for l in L]
    x = -24:0.15:24
    profiles = map(eachindex(L)) do j
        sys = forced_kdv_tabletop_system(1.2, -0.3, L[j])
        Symbol("eta_", j) => sys.profile.(x)
    end
    write_columns("tut5_krein_edge_fkdv"; epsilon = r.epsilon, gamma = r.gamma,
                  lambda = r.lambda, bound = r.bound, k = r.k, critical = r.critical,
                  frame = eachindex(L), half_spacing = L, n_plus = n, x, profiles...)
end

BLAS.set_num_threads(1)
tutorial_morse()
tutorial_qr()
tutorial_kato()
tutorial_pulses()
tutorial_edge()
println("Wrote the five tutorial data sets")
