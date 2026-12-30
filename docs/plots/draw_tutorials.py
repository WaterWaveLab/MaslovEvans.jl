# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Render each sweep once for the screen and at four matching positions for print."""

import numpy as np
from PIL import Image
import style
from style import hs, plt
from anim_helper import fig_to_rgb, save_gif
from draw import read, line, dots, zero, complex_plane


FRAMES = 32
SIZE = (6.25, 3.15)
DPI = 128


class Frame:
    """Place both axes in one animation frame or in a quadrant of the montage."""

    def __init__(self, fig, slot=None):
        self.fig = fig
        self.scale = 1 if slot is None else .5
        self.left = 0 if slot is None else (slot % 2) / 2
        self.base = 0 if slot is None else (1 - slot // 2) / 2

    def pos(self, x, y):
        return self.left + self.scale*x, self.base + self.scale*y

    def axis(self, side, y=.19, height=.565):
        x, y = self.pos(.111 + .49*side, y)
        ax = self.fig.add_axes([x, y, .36*self.scale, height*self.scale])
        ax.tick_params(labelsize=10, pad=3, direction="out")
        return ax

    def title(self, side, heading, caption=None, color=hs.PLUM):
        x = .291 + .49*side
        self.fig.text(*self.pos(x, .932), heading, fontsize=13.5, ha="center",
                      va="center", weight="bold", color=hs.NAVY)
        if caption:
            self.fig.text(*self.pos(x, .838), caption, fontsize=11.8, ha="center",
                          va="center", color=color)

    def legend(self, side, handles):
        self.fig.legend(handles=handles, ncol=len(handles), loc="center",
                        bbox_to_anchor=self.pos(.291 + .49*side, .838), fontsize=10.6,
                        handlelength=1.6, handletextpad=.35, columnspacing=1, borderpad=.1)


def nearest(x, number, limits=None):
    lo, hi = (x[0], x[-1]) if limits is None else limits
    return np.argmin(abs(x - (lo + (hi-lo)*number/(FRAMES-1))))


def point(ax, x, y, color=hs.TEAL):
    ax.plot(x, y, "o", color=color, mec="white", mew=.9, markersize=7.6, zorder=6)


def sweep(ax, x, y, j, i=0, **kwargs):
    line(ax, i, x, y, alpha=.21, linewidth=1.25, **kwargs)
    line(ax, i, x[:j+1], y[:j+1], linewidth=1.8, **kwargs)
    point(ax, x[j], y[j], hs.series(i)["color"])


def signed(value, digits=2):
    return f"{value:.{digits}f}".replace("-", "−")


def morse(frame, d, n):
    x, κ = d["x"], d["angle"]
    j = nearest(x, n, (-3.5, 3.5))
    frame.title(0, "Maslov angle at λ = 1.5", f"Position x = {signed(x[j])}")
    ax = frame.axis(0)
    ax.set_aspect("equal")
    t = np.linspace(0, 2*np.pi, 161)
    line(ax, 5, np.cos(t), np.sin(t), linestyle="-", linewidth=1.1)
    zero(ax)
    ax.axvline(0, color=hs.LILAC, lw=.8, ls="--")
    # Interpolate the measured, unwrapped angles on the circle. Straight
    # chords would move the trajectory inside the disk during a rapid turn.
    angle = np.interp(np.linspace(0, j, 4*j+1), np.arange(j+1), κ[:j+1])
    u, v = np.cos(angle), np.sin(angle)
    line(ax, 0, u, v, linewidth=1.8)
    line(ax, 1, [0, u[-1]], [0, v[-1]], linestyle="-")
    point(ax, u[-1], v[-1], hs.WINE)
    ax.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15), xticks=[-1, 0, 1],
           yticks=[-1, 0, 1], xlabel="Real part", ylabel="Imaginary part")
    frame.title(1, "Maslov index", "Two spectral scans")
    for row, (tag, label, limits, ticks) in enumerate([
            ("well", "Well", (-6, 3.5), [-5, 0, 3]),
            ("mixed", "LW–SW", (-.1, .3), [-.1, 0, .1, .2, .3])]):
        ax = frame.axis(1, .55-.36*row, .205)
        x, y = d["lambda_"+tag], d["index_"+tag]
        j = nearest(x, n, limits)
        sweep(ax, x, y, j, row, drawstyle="steps-mid")
        pad = .04*(limits[1]-limits[0])
        ax.set(xlim=(limits[0]-pad, limits[1]+pad), xticks=ticks,
               ylabel=label, yticks=[1, 2] if row else [0, 3],
               ylim=(.75, 2.25) if row else (-.5, 3.5))
    ax.set_xlabel("Spectral parameter λ")


def fronts(frame, d, n):
    frame.title(0, "KdV7 isotropy defect")
    ax = frame.axis(0)
    x = d["x"]
    j = nearest(x, n, (-45, 45))
    handles = []
    for i, key, label in [(0, "midpoint", "Midpoint"), (1, "rk4", "RK4")]:
        y = d[key]
        handles.append(line(ax, i, x[:j+1], y[:j+1], label, linewidth=1.1))
        point(ax, x[j], y[j], hs.series(i)["color"])
    ax.set(xlim=(-50, 50), xticks=[-40, 0, 40], xlabel="Position x", ylabel="α(Q)",
           yscale="log", ylim=(1e-18, 1e-5), yticks=10.**np.array([-16, -12, -8]))
    ax.minorticks_off()
    frame.legend(0, handles)
    x = d["x_front"]
    j = nearest(x, n, (-4, 4))
    count = (d["crossing_x"] <= x[j]).sum()
    frame.title(1, "Souriau subangles", f"Crossings so far   {count}")
    ax = frame.axis(1)
    for i in range(2):
        zero(ax, i)
        sweep(ax, x, d[f"turns_{i+1}"], j, i)
    ax.set(xlabel="Front position x", ylabel="Turns", ylim=(-.62, 1.68),
           xlim=(-4.4, 4.4), xticks=[-4, 0, 4], yticks=[-.5, 0, .5, 1, 1.5])


def kato(frame, d, n):
    j = nearest(d["theta"], n)
    for side, (tag, speed, scale, unit) in enumerate([
            ("slow", "0.4", 1e4, "(10⁻⁴)"), ("fast", "0.6", 1e3, "(10⁻³)")]):
        x, y = d[tag+"_re"]*scale, d[tag+"_im"]*scale
        phase = np.unwrap(np.angle(x + 1j*y))
        turns = (phase[j]-phase[0])/(2*np.pi)
        if abs(turns) < .005:
            turns = 0
        if n == FRAMES-1:
            assert abs(turns - (1-side)) < 1e-6
        frame.title(side, "Boussinesq   s = "+speed, f"Net turns   {signed(turns)}",
                    hs.series(side)["color"])
        ax = frame.axis(side)
        complex_plane(ax, x, y, unit, [-1, -.5, 0, .5, 1])
        if side:
            ax.set_xticks([-1, -.5, 0])
        sweep(ax, x, y, j, side)
        dots(ax, 2, x[:1], y[:1], markersize=5)


def pulses(frame, d, n):
    x, y = d["p"], d["transversality"]
    # Include the three singular couplings themselves. Parity is undefined
    # at a zero of the oriented intersection determinant.
    j = nearest(x, n)
    for event in np.flatnonzero(d["parity"] == 0):
        if n == round((FRAMES-1)*event/(len(x)-1)):
            j = event
    sign = int(d["parity"][j])
    message = "Parity   +1" if sign > 0 else "Parity   −1" if sign < 0 else "Tangency"
    frame.title(0, "Transversality", f"p = {signed(x[j])}     {message}",
                hs.NAVY if sign > 0 else hs.WINE)
    ax = frame.axis(0)
    zero(ax)
    sweep(ax, x, y, j)
    roots = x[d["parity"] == 0]
    dots(ax, 1, roots, np.zeros_like(roots), markersize=4.6)
    ax.set(xlabel="Coupling p", ylabel="T", xlim=(-2.1, 3.2),
           xticks=[-1.5, 0, 2.5], ylim=(-3.4, 2), yticks=[-3, -2, -1, 0, 1, 2])
    frame.title(1, "Kawahara 3(1,2)", f"Maslov index   {d['pulse_index'][0]:g}")
    ax = frame.axis(1)
    x, y = d["x"], d["wave"]
    j = nearest(x, n, (-20, 20))
    zero(ax)
    sweep(ax, x, y, j, 2, linestyle="-")
    ax.set(xlabel="Position x", ylabel="Profile", xlim=(-22, 22),
           xticks=[-20, 0, 20], ylim=(-.55, 1.25), yticks=[-.5, 0, .5, 1])


def edge(frame, d, n):
    x, y = d["epsilon"], d["gamma"]
    j = np.argmin(abs(x)) if n == 15 else nearest(x, n)
    label = "Bound state" if d["bound"][j] else "Resonance" if x[j] < 0 else "Threshold"
    frame.title(0, "Spectral edge", f"ε = {signed(x[j], 3)}     {label}",
                hs.NAVY if d["bound"][j] else hs.WINE)
    ax = frame.axis(0)
    zero(ax)
    ax.axvline(0, color=hs.LILAC, lw=.85, ls="--")
    for i, mask in [(0, x >= 0), (1, x <= 0)]:
        line(ax, i, x[mask], y[mask], linewidth=1.8)
    point(ax, x[j], y[j])
    ax.set(xlabel="Depth change ε", ylabel="Decay rate γ", xticks=[-.3, 0, .3],
           yticks=[-.1, 0, .1], xlim=(-.33, .33), ylim=(-.12, .12))
    length = d["half_spacing"][n]
    count = int(d["n_plus"][n])
    frame.title(1, "Forced KdV plateau", f"L = {length:.2f}     Count   {count}")
    ax = frame.axis(1)
    x, y = d["x"], d[f"eta_{n+1}"]
    line(ax, 0, x, y, linewidth=1.9)
    for l in [-length, length]:
        point(ax, l, np.interp(l, x, y), hs.WINE)
    ax.set(xlabel="Position x", ylabel="Elevation η", xticks=[-20, 0, 20],
           yticks=[0, .1, .2], xlim=(-24, 24), ylim=(-.02, .31))


TUTORIALS = [
    ("anim_maslov_morse", "tut1_maslov_morse", morse, [3, 12, 19, 30],
     "The Maslov angle rotates along a Pöschl–Teller well. Independent spectral "
     "scans show a rising index for the well and a reversal for the coupled waves."),
    ("anim_highdim_qr_fronts", "tut2_qr_fronts", fronts, [6, 12, 17, 28],
     "Midpoint and explicit RK4 advance the KdV7 frame. Two subangles on a "
     "separate front pass through three conjugate points."),
    ("anim_viscous_evans_kato", "tut3_boussinesq_kato", kato, [5, 12, 21, 31],
     "The Kato Evans curves traverse the same spectral circle. The slow pulse "
     "winds once about zero and the faster pulse has net winding zero."),
    ("anim_multipulse_precision", "tut4_multipulse_lt", pulses, [1, 9, 20, 30],
     "The reaction–diffusion determinant changes sign three times. A separate "
     "spatial scan traces the stationary three-pulse Kawahara wave."),
    ("anim_krein_edge_topography", "tut5_krein_edge_fkdv", edge, [1, 9, 15, 30],
     "The decay rate crosses zero from a resonance to a bound state. In a "
     "separate sweep the widening forced wave acquires ten positive directions."),
]


def render(stem, source, scene, selected, description):
    data = read(source)
    montage = plt.figure(figsize=tuple(2*x for x in SIZE), dpi=DPI, layout="none")
    # The gutter separates four paired views in ordinary reading order.
    for x, y in [([.5, .5], [.015, .985]), ([.015, .985], [.5, .5])]:
        montage.add_artist(plt.Line2D(x, y, transform=montage.transFigure,
                                     color=hs.LILAC, lw=.65, alpha=.6))
    for slot, n in enumerate(selected):
        scene(Frame(montage, slot), data, n)
    style.save(montage, stem, description)
    frames = []
    for n in range(FRAMES):
        fig = plt.figure(figsize=SIZE, dpi=DPI, layout="none")
        scene(Frame(fig), data, n)
        problems = hs.check_overlaps(fig)
        if problems:
            raise ValueError((stem, n, problems))
        frames.append(fig_to_rgb(fig))
        plt.close(fig)
    path = style.docs / "figures" / (stem + ".gif")
    for colors in (64, 48, 32):
        save_gif(frames, path, fps=12, max_colors=colors)
        if path.stat().st_size < 500_000:
            break
    with Image.open(path) as gif:
        if gif.n_frames != FRAMES or gif.info.get("loop") != 0:
            raise ValueError(f"Check the frame count or loop flag in {path}")
        if path.stat().st_size >= 500_000:
            raise ValueError(f"Reduce the size of {path}")
    print(f"Checked {stem} with {FRAMES} frames and {path.stat().st_size} bytes")


if __name__ == "__main__":
    for tutorial in TUTORIALS:
        render(*tutorial)
