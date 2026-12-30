# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the eight manual figures from the measured, downloadable columns."""

import numpy as np
import style
from style import hs, plt


def read(stem):
    records = np.genfromtxt(style.docs / "data" / (stem + ".csv"), names=True, delimiter=",")
    # Shorter groups of columns have trailing empty cells, never internal gaps.
    result = {}
    for name in records.dtype.names:
        values = records[name]
        count = np.count_nonzero(np.isfinite(values))
        if count == 0 or not np.isfinite(values[:count]).all():
            raise ValueError((stem, name))
        result[name] = values[:count]
    return result


def line(ax, i, x, y, label=None, every=None, **kwargs):
    settings = hs.series(i)
    if every is None:
        settings.pop("marker")
    settings.update(linewidth=1.55, markersize=4.2, markevery=every)
    settings.update(kwargs)
    return ax.plot(x, y, label=label, **settings)[0]


def dots(ax, i, x, y, label=None, every=1, **kwargs):
    return line(ax, i, x, y, label, every, linestyle="none", **kwargs)


def zero(ax, level=0):
    ax.axhline(level, color=hs.LILAC, lw=.8, ls="--", zorder=0)


def axes(fig, side, bottom=.16, top=.79):
    return fig.add_axes([.10 + side * .5, bottom, .37, top-bottom])


def pair(left, right):
    fig = plt.figure(figsize=(8.4, 3.85), dpi=120, layout="none")
    for side, title in enumerate([left, right]):
        fig.text(.285 + side * .50, .955, title, ha="center", va="center",
                 color=hs.NAVY, fontsize=12.5, weight="bold")
    return fig


def note(fig, side, text):
    fig.text(.285 + side * .50, .868, text, ha="center", va="center",
             fontsize=10, color=hs.PLUM)


def legend(fig, side, handles, size=9.8, columns=None):
    fig.legend(handles=handles, loc="center", ncol=columns or len(handles),
               bbox_to_anchor=(.285 + side * .5, .868), fontsize=size,
               handlelength=1.8, handletextpad=.4, borderpad=.1, columnspacing=.9,
               labelspacing=.25)


def split(fig, side, height=.48):
    top = axes(fig, side, height + .055, .79)
    bottom = axes(fig, side, .16, height - .025)
    top.tick_params(labelbottom=False)
    return top, bottom


def complex_plane(ax, x, y, unit, ticks=None):
    """Use equal physical lengths for the two components of D."""
    ax.set_aspect("equal", adjustable="box")
    ax.set(xlabel="Re D  " + unit, ylabel="Im D  " + unit)
    if ticks is not None:
        ax.set(xticks=ticks, yticks=ticks)
    ax.set_xlim(min(x.min(), 0) - .13, max(x.max(), 0) + .13)
    ax.set_ylim(min(y.min(), 0) - .13, max(y.max(), 0) + .13)
    zero(ax)
    ax.axvline(0, color=hs.LILAC, lw=.8, ls="--", zorder=0)
    ax.plot(0, 0, "+", color=hs.WINE, ms=10, mew=1.8, zorder=4)


def hero():
    k, b = read("hero_kdv7"), read("hero_boussinesq")
    fig = pair("Seventh-order KdV solitary wave", "Good Boussinesq pulse")
    a, c = split(fig, 0)
    x = k["lambda"]
    line(a, 2, x, k["maslov"], drawstyle="steps-mid", linestyle="-")
    a.set(ylabel="Maslov index", yticks=range(4), ylim=(-.2, 3.2))
    zero(c)
    ext = line(c, 0, x, k["evans_exterior"], "Exterior")
    qr = dots(c, 1, x, k["evans_qr"], "QR", 8)
    c.set(xlabel="Spectral parameter λ", ylabel="Evans D", yticks=[-.06, 0, .06])
    for ax in a, c:
        ax.set(xlim=(x[0], x[-1]), xticks=[-.3, -.2, -.1, 0, .1])
    legend(fig, 0, [ext, qr])
    note(fig, 1, "s = 0.4     ·     Kato continuation     ·     winding 1")
    ax = axes(fig, 1)
    x, y = b["evans_re"]*1e4, b["evans_im"]*1e4
    complex_plane(ax, x, y, "(10⁻⁴)", np.arange(-1, 1.1, .5))
    line(ax, 0, x, y)
    dots(ax, 2, x[:1], y[:1], markersize=6)
    for i in (12, 70):
        ax.annotate("", (x[i+2], y[i+2]), (x[i-2], y[i-2]),
                    arrowprops=dict(arrowstyle="-|>", color=hs.NAVY, lw=1.5,
                                    shrinkA=0, shrinkB=0))
    style.save(fig, "hero_maslov_evans",
               "The KdV7 Maslov index rises at three Evans zeros. The Kato image of "
               "the circle centred at 0.16 with radius 0.05 encircles zero once.")


def attraction():
    key = "lambda2_attractivity"
    data = read(key)
    fig = pair("Attraction to the Lagrangian planes", "Number of propagated entries")
    ax = axes(fig, 0)
    x = data["scaled_x"]
    first = line(ax, 0, x, data["i1"], "I₁   slope −2", 60)
    second = line(ax, 1, x, data["i2"], "I₂   slope −1", 60)
    ax.set(xlabel="Scaled distance σ₊ x", ylabel="Relative defect", yscale="log",
           xlim=(-.15, 9.15), xticks=[0, 3, 6, 9], yticks=10.**np.arange(-8, 1, 2))
    legend(fig, 0, [first, second])
    ax = axes(fig, 1)
    d = data["dimension"]
    ext = line(ax, 0, d, data["exterior_size"], "Exterior   C(2n, n)", 1)
    qr = line(ax, 1, d, data["qr_size"], "QR   2n²", 1)
    ax.set(xlabel="Phase dimension 2n", ylabel="Entries", yscale="log",
           xticks=[2, 6, 10, 14, 18, 20], yticks=10.**np.arange(0, 6))
    ax.axvline(6, color=hs.TEAL, lw=.9, ls=":", zorder=0)
    legend(fig, 1, [ext, qr])
    style.save(fig, key, "The normalized exterior defects decay at rates twice and "
               "once the unstable trace. Exterior storage exceeds QR storage from dimension six.")


def qr_drift():
    key = "qr_symplectic_drift"
    data = read(key)
    fig = pair("Isotropy along the KdV7 pulse", "Additivity on a reaction–diffusion ring")
    ax = axes(fig, 0)
    lines = []
    for i, t, key_y, label in [(0, "x", "midpoint", "Midpoint 0.30"),
                               (1, "x", "rk4", "RK4 0.30"), (2, "x_fine", "rk4_fine", "RK4 0.15")]:
        lines.append(line(ax, i, data[t], data[key_y], label, linewidth=1.05))
    ax.set(xlabel="Position x", ylabel="Isotropy defect α(Q)", yscale="log",
           xticks=[-60, -30, 0, 30, 60], xlim=(-66, 66),
           yticks=10.**np.arange(-16, -5, 2))
    legend(fig, 0, lines, 9.2)
    ax = axes(fig, 1)
    d = data["dimension"]
    a = line(ax, 0, d, data["exact"], "Exact block sum")
    b = dots(ax, 1, d, data["maslov"], "QR", markersize=6)
    ax.set(xlabel="Phase dimension 2n", ylabel="Index at λ = 0.15",
           xticks=d, yticks=range(2, 7))
    legend(fig, 1, [a, b])
    style.save(fig, key, "At steps 0.30 and 0.15 explicit Runge–Kutta loses isotropy. "
               "Midpoint maintains it at roundoff. QR counts match all five exact block sums.")


def lwsw():
    key = "lwsw_monotone_vs_nonmonotone"
    d = read(key)
    fig = pair("Monotone coupling, ν = 0.20", "Indefinite weight, ν = 0.21")
    a = axes(fig, 0)
    x = d["lambda"]
    lines = [line(a, 0, x, d["index_6d"], "6D", drawstyle="steps-mid"),
             dots(a, 1, x, d["index_2d"] + d["index_4d"], "2D + 4D", 8),
             line(a, 2, x, d["index_4d"], "4D", drawstyle="steps-mid"),
             line(a, 3, x, d["index_2d"], "2D", drawstyle="steps-mid")]
    a.set(xlabel="Spectral parameter λ", ylabel="Maslov index", yticks=range(5),
          ylim=(-.3, 4.3), xlim=(-1.33, .38), xticks=[-1.2, -.8, -.4, 0, .3])
    legend(fig, 0, lines, 9.4)
    # Resolve the first crossing on a separate scale near the edge λ = −1.
    x, y, f = d["lambda_indefinite"], d["index_indefinite"], d["evans_indefinite"]
    j = np.flatnonzero(f[:-1]*f[1:] < 0)
    roots = x[j] - f[j]*(x[j+1]-x[j])/(f[j+1]-f[j])
    levels = (y[j-1] + y[j+2])/2
    a = fig.add_axes([.60, .16, .095, .63])
    b = fig.add_axes([.725, .16, .245, .63])
    for ax, lim in [(a, (-1, -.998)), (b, (-.998, .41))]:
        inside = (x >= lim[0]) & (x <= lim[1])
        visible = (roots >= lim[0]) & (roots <= lim[1])
        step = line(ax, 0, x[inside], y[inside], "Index", drawstyle="steps-mid")
        mark = dots(ax, 1, roots[visible], levels[visible], "Evans zeros", markersize=5)
        ax.set(ylim=(.75, 4.25), yticks=range(1, 5), xlim=lim)
    a.set(ylabel="Maslov index", xlabel="λ", xticks=[-.999], xticklabels=["−0.999"])
    b.set(xlabel="λ", xticks=[-.75, -.4, 0, .35])
    b.tick_params(labelleft=False)
    legend(fig, 1, [step, mark])
    style.save(fig, key, "The two subsystems add to the monotone index. The indefinite "
               "pencil loses three turns and gains two. A magnified left edge resolves the first zero.")


def crossings(ax, x, first, second, points):
    for angle in (first, second):
        values = np.interp(points, x, angle)
        mask = np.abs(values - np.rint(values)) < .02
        dots(ax, 2, points[mask], np.rint(values[mask]), markersize=5)


def periodic():
    key = "periodic_fronts"
    d = read(key)
    fig = pair("Cnoidal waves and the solitary limit", "Subangles along a two-channel front")
    upper = axes(fig, 0, .51, .79)
    x = d["iterations"]
    r = d["residual"]
    ratio = d["power_ratio"][0]
    a = line(upper, 0, x, r, "Residual", 3)
    b = line(upper, 1, x, r[4] * ratio**(x-x[4]), "Multiplier prediction")
    upper.set(xlabel="Period iterations", ylabel="Residual", yscale="log",
              yticks=10.**np.array([-12, -8, -4]), xticks=[1, 10, 20, 30])
    legend(fig, 0, [a, b])
    ax = axes(fig, 0, .16, .293)
    hom = line(ax, 1, d["period"], d["solitary"], "Solitary limit", linewidth=1.7)
    per = dots(ax, 0, d["period"], d["periodic"], "Periodic")
    fig.legend(handles=[per, hom], loc="center", ncol=2, bbox_to_anchor=(.285, .337),
               fontsize=9.8, handlelength=1.8, borderpad=.1)
    ax.set(xlabel="Cnoidal period 2K(m)", ylabel="Index", ylim=(.55, 1.45),
           yticks=[1], xticks=[4, 6, 8, 10, 12])
    ax = axes(fig, 1)
    for j in range(2):
        zero(ax, j)
    x = d["x"]
    a = line(ax, 0, x, d["turns_1"], "Branch 1")
    b = line(ax, 1, x, d["turns_2"], "Branch 2")
    crossings(ax, x, d["turns_1"], d["turns_2"], d["crossing_x"])
    ax.set(xlabel="Position x", ylabel="Subangle / (2π)",
           xlim=(-5, 5), yticks=[-.5, 0, .5, 1, 1.5], ylim=(-.6, 1.7))
    legend(fig, 1, [a, b])
    style.save(fig, key, "The periodic power residual falls geometrically. The cnoidal "
               "indices coincide with the solitary value one. Two front subangles cross "
               "integer levels three times in the positive direction.")


def evans():
    key = "boussinesq_burgers_evans"
    d = read(key)
    fig = pair("Real Evans functions for two speeds", "Burgers shock at λ = 0.2")
    a, b = split(fig, 0)
    for ax, speed, scale, label in ((a, "04", 1e4, "s = 0.4"), (b, "06", 1e3, "s = 0.6")):
        comp = line(ax, 0, d["lambda"], d["compound_"+speed]*scale, "Compound")
        drury = dots(ax, 1, d["lambda"], d["drury_"+speed]*scale, "Drury", every=5)
        zero(ax)
        unit = "10⁻⁴" if speed == "04" else "10⁻³"
        ax.set(xlim=(0, .22), xticks=[0, .05, .1, .15, .2], ylabel=label+"\nD  ("+unit+")")
    b.set_xlabel("Spectral parameter λ")
    legend(fig, 0, [comp, drury])
    ax = axes(fig, 1)
    n = d["fine_steps"]
    f = line(ax, 0, n, d["float64"], "Float64", 1)
    g = line(ax, 1, n, d["double64"], "Double64", 1, markersize=6)
    h = dots(ax, 2, n, d["bigfloat"], "BigFloat", markersize=3)
    ax.set(xlabel="Fine steps per side after extrapolation", ylabel="Absolute Evans error",
           xscale="log", yscale="log", yticks=10.**np.arange(-20, -10, 2))
    ax.set_xticks(n, n.astype(int))
    ax.xaxis.set_minor_locator(plt.NullLocator())
    legend(fig, 1, [f, g, h], 9.5)
    style.save(fig, key, "The two Evans solvers agree at both speeds. Only the slow pulse "
               "has a positive zero in the scan. The Burgers errors use exact incoming data "
               "and fifth-order extrapolation on nested grids. Double64 and BigFloat coincide.")


def pulses():
    key = "transversality_multipulse"
    d = read(key)
    fig = pair("Two coupled reaction–diffusion pulses", "Kawahara profiles and Maslov indices")
    ax = axes(fig, 0)
    zero(ax)
    exact = line(ax, 0, d["p"], d["exact"], "Exact")
    num = dots(ax, 1, d["p"], d["numerical"], "Shooting", every=4)
    p = d["p"][d["parity"] == 0]
    flips = dots(ax, 2, p, np.zeros_like(p), "Parity flip", marker="o",
                 markersize=7.2, markeredgewidth=1.6, zorder=5)
    ax.set(xlabel="Coupling p", ylabel="Transversality T", xlim=(-2, 3.1),
           xticks=[-1.5, 0, 1, 2.5])
    legend(fig, 0, [exact, num, flips])
    a = axes(fig, 1, .50, .79)
    lines = []
    for i, tag, code in [(3, "1", "1"), (0, "21", "2(1)"),
                         (1, "22", "2(2)"), (2, "312", "3(1,2)")]:
        label = f"{code} (I={d['index_'+tag][0]:g})"
        lines.append(line(a, i, d["x"], d["wave_"+tag], label, linewidth=1.35))
    a.set(xlabel="Position x at P = −1.5", ylabel="Profile", yticks=[0, .5, 1],
          xlim=(-26, 26), xticks=[-20, -10, 0, 10, 20])
    # Matplotlib fills columns first. Read the pulse codes across each row.
    legend(fig, 1, [lines[0], lines[2], lines[1], lines[3]], 9.4, columns=2)
    b = axes(fig, 1, .16, .33)
    line(b, 2, d["N"], d["residual"], every=1)
    b.set(xlabel="Fourier budget N for 3(1,2) in Double64", ylabel="Residual",
          yscale="log", yticks=10.**np.arange(-30, -5, 12), xticks=[128, 256, 384, 512])
    style.save(fig, key, "Open circles mark parity flips at −1.5, 0 and 2.5. "
               "The Kawahara waves 1, 2(1), 2(2) and 3(1,2) have Maslov indices "
               "1.5, 3.5, 2.5 and 4.5 respectively. The Fourier residual "
               "of the three-pulse wave falls below ten to the power minus thirty.")


def edge():
    key = "krein_edge_fkdv"
    d = read(key)
    fig = pair("A mode at the spectral edge", "Forced KdV at F = 1.2 and β = −0.3")
    a, b = split(fig, 0)
    x = d["epsilon"]
    for ax in a, b:
        ax.axvline(0, color=hs.LILAC, lw=.85, ls=":", zorder=0)
        ax.set(xlim=(-.32, .32), xticks=[-.3, -.15, 0, .15, .3])
    zero(a)
    tan = line(a, 2, x, x/3, "Slope 1/3")
    # Sample symmetrically about zero without assigning the threshold to a sheet.
    at_edge = x == 0
    assert at_edge.sum() == 1 and np.array_equal(d["bound"], x > 0)
    branches = []
    for i, mask, label in [(1, x < 0, "Resonance"), (0, x > 0, "Bound state")]:
        sampled = np.flatnonzero(mask)
        if i == 1:
            sampled = sampled[::-1]
        j = sampled[5::6]
        branches.append(dots(a, i, x[j], d["gamma"][j], label))
        line(b, i, x[sampled], d["lambda"][sampled], every=(9, 10))
    for ax, field in [(a, "gamma"), (b, "lambda")]:
        threshold = dots(ax, 3, x[at_edge], d[field][at_edge], "Threshold",
                         marker="D", markersize=6, markeredgewidth=1.5, zorder=5)
    a.set(ylabel="Decay rate γ", yticks=[-.1, 0, .1], ylim=(-.12, .12))
    b.set(xlabel="Change in well depth ε", ylabel="λ = 1 − γ²", yticks=[.99, .995, 1],
          ylim=(d["lambda"].min()-.0007, 1.0012))
    legend(fig, 0, [*branches, threshold, tan], 9.4, columns=2)
    ax = axes(fig, 1)
    k, lengths = d["k"], d["critical"]
    # Anchor the asymptotic increment at the first measured threshold.
    ref = line(ax, 2, k, lengths[0]+(k-1)*d["spacing"], "Limiting slope")
    curve = line(ax, 0, k, lengths, "Shooting", linewidth=1.15)
    table = dots(ax, 1, k, d["printed"], "Table 1", markersize=5.5)
    ax.set(xlabel="Threshold number k", ylabel="Critical half-spacing Lₖ",
           xticks=k, yticks=[2, 5, 8, 11, 14], ylim=(1.4, 16))
    legend(fig, 1, [curve, table, ref], 9.4)
    style.save(fig, key, "Diamonds mark the threshold at zero depth change, "
               "where the decay exponent vanishes and the spectral parameter equals one. "
               "The exponent changes sign with slope one third. "
               "The forced KdV thresholds approach equal spacing. The fourth differs "
               "from the printed table by about 0.00026.")


if __name__ == "__main__":
    for draw in (hero, attraction, qr_drift, lwsw, periodic, evans, pulses, edge):
        draw()
        print(f"Checked and saved {draw.__name__}")
