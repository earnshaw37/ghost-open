"""Draw the vector figures from the experiment reports and models."""

from io import StringIO
import json
from pathlib import Path
import re
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov

if __name__ == "__main__":
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(Path("src")))

from ghost_open import adaptation, clocks, coarse, emergence, ep, reporters


INK, SLATE, GRID = "#142e43", "#455f73", "#dbe3e8"
BLUE, RED, GREEN, PURPLE, GOLD = "#1766a0", "#bc431f", "#007663", "#784996", "#9a6400"
STYLE = {
    "svg.hashsalt": "ghost-open", "svg.fonttype": "none",
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#8ca1af", "axes.linewidth": 0.8,
    "axes.axisbelow": True, "axes.labelpad": 6,
    "xtick.color": SLATE, "ytick.color": SLATE,
    "xtick.labelsize": 10, "ytick.labelsize": 10,
    "lines.linewidth": 2, "lines.solid_capstyle": "round",
    "legend.fontsize": 10, "legend.frameon": False,
}


def report(name):
    return json.loads((Path("results") / f"{name}.json").read_text(encoding="utf-8"))["checks"]


def section(fig, y, letter, heading):
    fig.text(.027, y, letter, va="center", color=BLUE, fontsize=17, weight="bold")
    fig.text(.065, y, heading, va="center", fontsize=15, weight="bold")
    fig.add_artist(Line2D([.027, .974], [y-.028]*2, color=GRID, lw=1))


def panel(fig, bounds, heading, xlabel, ylabel):
    ax = fig.add_axes(bounds)
    ax.set_title(heading, loc="left", pad=10, fontsize=12, weight="bold")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(axis="y", color=GRID, lw=.7)
    return ax


def log_axis(axis, ticks):
    # Plain text labels keep the SVG searchable, even for powers of ten.
    axis.set_ticks(ticks, labels=[f"{tick:g}" for tick in ticks])
    axis.set_minor_locator(mpl.ticker.NullLocator())


def callout(ax, x, y, label, offset, color):
    ax.plot(x, y, "o", color=color, mec="white", ms=7, zorder=4, clip_on=False)
    ax.annotate(label, (x, y), xytext=offset, textcoords="offset points",
                color=color, fontsize=10, weight="bold", va="center",
                ha="left" if offset[0] >= 0 else "right",
                arrowprops={"arrowstyle": "-", "color": color, "lw": .9, "shrinkB": 4})


TOP = (.095, .606, .374, .264), (.596, .606, .374, .264)
BOTTOM = (.095, .123, .374, .264), (.596, .123, .374, .264)


def joint_prediction(control):
    """Match the unit initial, private and process variances of coarse.feedback."""
    trajectory = [1.]
    for _ in range(control["steps"]):
        p = trajectory[-1]
        precision = coarse.joint_budget(control["k"], control["bits"], p)
        trajectory.append(control["growth"]**2 * p / precision + 1)
    return trajectory


def adaptation_and_budgets():
    steps, budgets = report("01_adaptation"), report("02_coarse")
    fig = Figure(figsize=(11.4, 8.4))
    section(fig, .959, "A", "Transient adaptation and the Bode integral")
    ax = panel(fig, TOP[0], "Zero steady response", "Time after step, t", "Cross-response  |F(t)|")
    ax.set(xscale="log", yscale="log", xlim=(.01, 1e5), ylim=(.025, 9))
    log_axis(ax.xaxis, [.01, .1, 1, 10, 100, 1000, 10000, 100000])
    log_axis(ax.yaxis, [.05, .1, .2, .5, 1, 2, 5])
    ax.axhspan(.025, .5, color=BLUE, alpha=.06)
    ax.axhline(.5, ls="--", color=SLATE, lw=1.3)
    t = np.geomspace(.01, 1e5, 300)
    passive = adaptation.ReceptorMemory()
    ax.plot(t, [passive.normalized_step(v) for v in t], color=BLUE)
    # Exact derivative at zero field (note 1). A finite-step quotient differs.
    four = 5/np.sqrt(2) * np.exp(-4*t) * np.sin(2*t)
    ax.plot(t, abs(four), color=GREEN)
    ax.plot(t, [abs(adaptation.ring_response(v)[0][1]) for v in t], color=RED)
    r = steps["receptor"]
    callout(ax, r["peak_time"], r["normalized_peak"],
            f"Spin pair   {r['normalized_peak']:.5f}", (14, -31), BLUE)
    point = 5/np.sqrt(2) * np.exp(-1) * np.sin(.5)
    callout(ax, .25, point, f"4 states   {point:.3f}", (21, 12), GREEN)
    cross = steps["six_states"]["cross_at_1"]
    callout(ax, 1, abs(cross), f"6 states   F(1) = −{abs(cross):.3f}", (10, -15), RED)
    ax.text(.46, .114, "Equilibrium  ≤  1/2", transform=ax.transAxes, fontsize=10)

    d = steps["driven"]
    ax = panel(fig, TOP[1], f"Driven feedback at σ = {d['entropy_rate_over_kB']:g}",
               "Angular frequency, ω", "Log sensitivity   ln |S(iω)|")
    loop = adaptation.Feedback(1, 10, 10, 1)
    omega = np.sort(np.append(np.linspace(0, 30, 320), d["crossing"]))
    s = np.array([loop.log_sensitivity(w) for w in omega])
    for sign, color in ((-1, BLUE), (1, RED)):
        ax.fill_between(omega, 0, s, where=sign*s >= 0, color=color, alpha=.2,
                        interpolate=True)
    ax.axhline(0, color=SLATE, lw=.9)
    ax.plot(omega, s, color=INK)
    ax.set(xlim=(0, 30), ylim=(-5, 2), yticks=range(-5, 3))
    ax.text(14, 1.07, "Amplification", color=RED, weight="bold")
    ax.text(.62, -.64, "Rejection", color=BLUE, weight="bold", fontsize=10)
    ax.grid(False)
    for y, label, value, color in (
        (-2.25, f"0 to {d['crossing']:.2f}", d["log_area_low"], BLUE),
        (-3.1, f"{d['crossing']:.2f} to ∞", d["log_area_high"], RED),
        (-4.2, "Total area", d["log_area_total"], INK),
    ):
        ax.text(13, y, label, color=color)
        area = f"{value:+.3f}".replace("-", "−") if abs(value) > 1e-10 else "0"
        ax.text(28, y, area, ha="right", color=color, weight="bold")

    section(fig, .476, "B", "Precision and stability under fixed information budgets")
    p = budgets["relative_precision"]
    ax = panel(fig, BOTTOM[0], f"Static sensing at {p['bits']:g} bits, variance ratio {p['snr']:g}",
               "Number of sensors, k", "Prior / posterior variance")
    ax.set(xscale="log", yscale="log", xlim=(.96, 34), ylim=(4, 125))
    log_axis(ax.xaxis, [1, 2, 3, 4, 8, 16, 32])
    log_axis(ax.yaxis, [5, 8, 12, 20, 40, 80])
    counts = np.arange(1, 33)
    for fn, label, color, marker in (
        (coarse.pooled, "Physical pooling", BLUE, "o"),
        (coarse.joint_budget, "Joint information", GREEN, "s"),
        (coarse.distributed, "Equal marginal rates", RED, "^"),
    ):
        y = [fn(int(k), p["bits"], p["snr"]) for k in counts]
        ax.plot(counts, y, color=color, marker=marker, ms=4, label=label,
                markevery=[0, 1, 2, 3, 7, 15, 31])
    best = p["optimal_count"]
    value = p["distributed"][p["counts"].index(best)]
    callout(ax, best, value, f"k* = {best}", (8, -16), RED)
    ax.legend(loc="upper left")

    c = budgets["feedback"]
    heading = f"Feedback at {c['bits']:g} bits per step, k = {c['k']}, g = {c['growth']:g}"
    ax = panel(fig, BOTTOM[1], heading,
               "Feedback step", "Prediction variance")
    ax.set(yscale="log", xlim=(0, c["steps"]), ylim=(.8, 3e5), xticks=range(0, c["steps"]+1, 4))
    log_axis(ax.yaxis, [1, 10, 100, 1000, 10000, 100000])
    for name, label, color, offset in (
        ("pooled", "Physical pooling", BLUE, (-30, -12)),
        ("joint_budget", "Joint information", GREEN, (-30, 20)),
        ("distributed", "Equal marginal rates", RED, (-40, 0)),
    ):
        if name == "joint_budget":
            curve = joint_prediction(c)
        else:
            curve, _ = coarse.feedback(c["k"], c["bits"], c["growth"], name, c["steps"])
        ax.plot(curve, color=color)
        value = curve[-1]
        number = f"{value:,.0f}" if value > 100 else f"{value:.2f}"
        callout(ax, c["steps"], value, f"{label}   {number}", offset, color)
    return fig


def spectral_loops(w):
    """Three-channel loops before normalization, with nonzero spectral edges."""
    h = 1 / (1 + 1j*w*np.array([.25, .5, 1.]))
    ring = reporters.ring_spectrum(3, 1, w)
    q = 2*np.eye(3) + np.ones((3, 3))
    reversible = reporters.ou_spectrum(-np.eye(3), q, w)
    driven = reporters.ou_spectrum(-np.diag([1., 2., 4.]), q, w)
    return [reporters.triad(s) for s in (
        ring, reporters.observed(ring, h, [3, 1, 4]),
        reporters.observed(reversible, h), driven,
    )]


def cycle_curves(example, omega, time):
    """Evaluate the same centered readout in frequency and time domains."""
    q = clocks.cycle_generator(example["exits"])
    p = clocks.stationary(q)
    u = np.array(example["readout"], dtype=float)
    g = u - p @ u
    spectrum = np.array([clocks.scalar_psd(q, u, w) for w in omega])
    covariance = np.array([(p*g) @ expm(q*t) @ g for t in time])
    return spectrum / clocks.scalar_psd(q, u, 0), covariance / ((p*g) @ g)


def reporter_gauge_and_clocks():
    data, examples = report("03_reporters"), report("04_clocks")["spectral_examples"]
    fig = Figure(figsize=(12.1, 9.6))
    section(fig, .959, "A", "Reporter lag and time reversal")
    axes = [(.089 + i*.325, .641, .233, .239) for i in range(3)]
    ax = panel(fig, axes[0], "Reversible bath", "Reporter lag, τ₂", "Circulation, Ω")
    tau = np.geomspace(.25, 4, 100)
    # The lifted stationary covariance entry E[z₁ v₂] is the signed area rate.
    values = [reporters.reporter_ou(1, .75, (.5, t))[2][0, 3] for t in tau]
    ax.set(xscale="log", xlim=(.25, 4), ylim=(-.16, .145))
    log_axis(ax.xaxis, [.25, .5, 1, 2, 4])
    ax.axhline(0, color=SLATE, lw=.9)
    ax.plot(tau, values, color=BLUE)
    ax.text(.28, .107, "τ₁ = 0.5", color=SLATE)
    callout(ax, 2, data["omega"], f"Ω = {data['omega']:.2f}", (-5, -29), BLUE)

    ax = panel(fig, axes[1], "Positions and velocities",
               "Sampling interval, h", "Reversal KL rate")
    steps = [.5, .25, .125, .0625, .03125]
    # Only the analytic transition rate is used. Minimize auxiliary path draws.
    rates = [reporters.trajectories(dt=h, paths=2, steps=4)["grid_rate"] for h in steps]
    ax.set(xlim=(.52, -.015), ylim=(.89, 1.20), xticks=[.5, .375, .25, .125, 0])
    ax.set_xticklabels(["1/2", "3/8", "1/4", "1/8", "0"])
    ax.axhline(data["path_kl_rate"], color=SLATE, lw=1.3, ls="--")
    ax.text(.5, 1.17, "Path limit   81/70", fontsize=10, color=SLATE)
    ax.plot(steps, rates, "o-", color=BLUE)
    callout(ax, data["dt"], data["grid_rate"], f"{data['grid_rate']:.4f}", (6, -39), BLUE)

    ax = panel(fig, axes[2], "Three-channel Wilson loop",
               "Angular frequency, ω", "Im(W) / |W|")
    omega = np.linspace(0, 20, 121)
    loops = np.array([spectral_loops(w) for w in omega])
    ring, filtered, lagged, complete = (loops.imag / abs(loops)).T
    ax.set(xlim=(0, 20), ylim=(-.12, 1.08), yticks=[0, .5, 1])
    ax.plot(omega, ring, color=RED)
    ax.plot(omega[::10], filtered[::10], "o", color=RED, mfc="white", ms=5)
    ax.plot(omega, lagged, color=BLUE)
    ax.plot(omega[::10], complete[::10], "s", color=PURPLE, mfc="white", ms=5)
    ax.text(3.7, .64, "Driven ring", color=RED, weight="bold")
    ax.text(3.7, .52, "Circles after filtering", color=RED, fontsize=10)
    ax.text(2.2, .25, "Lagged equilibrium", color=BLUE, fontsize=10)
    ax.text(2.2, .12, f"□  Complete graph   σ = {data['complete_entropy_rate']:g}",
            color=PURPLE, fontsize=10)

    section(fig, .522, "B", "Spectral peaks and negative correlations in one-way cycles")
    left = panel(fig, (.089, .19, .383, .253), "Power relative to zero frequency",
                 "Angular frequency, ω", "S(ω) / S(0)")
    left.set(xscale="log", xlim=(.1, 200), ylim=(0, 2.65), yticks=np.arange(0, 2.6, .5))
    log_axis(left.xaxis, [.1, .3, 1, 3, 10, 30, 100, 200])
    left.axhline(4/3, color=SLATE, lw=1.2, ls="--")
    left.text(.12, 1.415, "4/3", color=SLATE, weight="bold")
    right = panel(fig, (.59, .19, .383, .253), "Autocovariance on a symmetric log scale",
                  "Time lag, t", "C(t) / C(0)")
    right.set_xscale("log")
    right.set_yscale("symlog", linthresh=.012)
    right.set(xlim=(.01, 6), ylim=(-.11, 1.2))
    log_axis(right.xaxis, [.01, .03, .1, .3, 1, 3, 6])
    log_axis(right.yaxis, [-.06, -.01, -.005, 0, .01, .1, 1])
    right.axhspan(-.08, 0, color=BLUE, alpha=.06)
    right.axhline(0, color=SLATE, lw=.9)
    omega = np.geomspace(.1, 200, 240)
    time = np.geomspace(.01, 6, 240)
    for i, (key, label, note, color, symbol) in enumerate((
        ("three", "M = 3   Asymmetric", "Ceiling  4/3", BLUE, "o"),
        ("uniform", "M = 4   Uniform", "Peak  (1 + √2) / 2", GOLD, "s"),
        ("erlang", "M = 4   Erlang-3", "Fast limit  3/2", GREEN, "^"),
        ("bipolar", "M = 4   Bipolar", "Real modes, limit  2", PURPLE, "D"),
        ("five", "M = 5   Example", "Above 2 at ω = 10", RED, "v"),
    )):
        example = examples[key]
        spectrum, covariance = cycle_curves(example, omega, time)
        left.plot(omega, spectrum, color=color, lw=1.8)
        left.plot(example["frequency"], example["ratio"], symbol,
                  ms=7, color=color, mec="white", zorder=4)
        right.plot(time, covariance, color=color, lw=1.8)
        j = np.argmin(covariance)
        right.plot(time[j], covariance[j], symbol, ms=5.5, color=color, mec="white", zorder=4)
        x = .113 + i*.193
        fig.add_artist(Line2D([x], [.088], color=color, marker=symbol, ms=6))
        fig.text(x, .055, label, color=color, fontsize=10, weight="bold", ha="center")
        fig.text(x, .03, note, fontsize=10, ha="center")
    five = examples["five"]
    left.text(.115, 2.34, f"{five['ratio']:.3f} at ω = {five['frequency']:g}",
              color=RED, weight="bold")
    return fig


def sample_drifts(g, max_cost, count=320):
    """Sample stable drifts of both spectral types at a common margin (note 5)."""
    rng = np.random.default_rng(510)
    samples = []
    for sigma in rng.uniform(0, max_cost, count):
        # A = -m I + diag(d, -d) + w J. Orthogonal rotations leave the
        # optimized values invariant. Match sigma = 2 w² / m point by point.
        real_pair = rng.random() < .5
        m = g * (1 + rng.uniform(.01, 4)) if real_pair else g
        w = np.sqrt(sigma*m/2)
        d = np.hypot(m-g, w) if real_pair else w*rng.random()
        drift = np.array([[d-m, w], [-w, -d-m]])
        c = solve_continuous_lyapunov(drift, -2*np.eye(2))
        h = np.linalg.inv(-drift)
        snr = np.linalg.eigvalsh(h.T @ np.linalg.solve(c, h))[-1]
        rate = np.linalg.eigvalsh(c)[-1]/2
        samples.append([sigma, snr, rate])
    return np.array(samples).T


def exceptional_point_tradeoffs():
    data = report("05_ep")
    b, g = data["b"], data["g"]
    sweep = data["sweep"]
    point = next(row for row in sweep if row["epsilon"] == 0)
    fig = Figure(figsize=(11.4, 8.4))
    section(fig, .959, "A", f"Crossing an exceptional point at b = {b:g}, g = {g:g}")
    x = np.linspace(sweep[0]["epsilon"], sweep[-1]["epsilon"], 401)
    split = panel(fig, TOP[0], "Eigenvalue separation", "Lower link, ε", "Absolute splitting")
    info = panel(fig, TOP[1], "Information about the lower link",
                 "Lower link, ε", "Fisher information or rate")
    for ax in (split, info):
        ax.set(xlim=(x[0], x[-1]), xticks=np.linspace(x[0], x[-1], 5))
        ax.axvline(0, color=SLATE, ls="--", lw=1)
    split.set(ylim=(-.04, 1))
    split.plot(x, 2*np.sqrt(abs(b*x)), color=PURPLE)
    split.text(.036, .32, f"2√|{b:g}ε|", color=PURPLE, fontsize=14, weight="bold")
    callout(split, 0, point["splitting"], "EP", (11, 17), PURPLE)

    snapshot = [ep.link_information(b, e, g) for e in x]
    rate = [ep.path_rate(ep.covariance(b, e, g)) for e in x]
    info.plot(x, snapshot, color=BLUE)
    info.plot(x, rate, color=RED)
    info.set(ylim=(1, 3))
    callout(info, 0, point["snapshot"], f"Snapshot FI   {point['snapshot']:.2f}",
            (-19, 48), BLUE)
    callout(info, 0, point["path"], f"Path FI rate   {point['path']:.2f}", (11, -23), RED)

    section(fig, .476, "B", f"Optimal two-dimensional sensors at fixed stability margin g = {g:g}")
    snr = panel(fig, BOTTOM[0], "Constant force of unit norm",
                "Entropy production rate, σ", "Static SNR²")
    path = panel(fig, BOTTOM[1], "Drift tangent of unit norm",
                 "Entropy production rate, σ", "Trajectory FI rate")
    cost = np.linspace(0, 4, 241)
    bounds = np.array([ep.optimal_bounds(g, s) for s in cost])
    samples = sample_drifts(g, cost[-1])
    # Normal rotations match both cost and margin. Their values are independent
    # of the chosen unit force or tangent. EP values depend on orientation.
    normal, tilted = [], []
    tangent = np.outer([0., 1.], [1., -3.])/np.sqrt(10)
    for link in np.sqrt(2*g*cost):
        a = ep.sensor(link/2, -link/2, g)
        c = ep.covariance(link/2, -link/2, g)
        normal.append([ep.mean_snr2(a, c, np.array([1., 0.])), ep.path_rate(c)])
        tilted.append(ep.path_rate(ep.covariance(link, 0, g), tangent))
    for i, (ax, reference) in enumerate(((snr, "max_snr2"), (path, "max_path_rate"))):
        ax.set(xlim=(0, 4), xticks=range(5))
        ax.scatter(samples[0], samples[i+1], s=10, lw=0, color="#829bac",
                   alpha=.62, label="Random drifts")
        ax.plot(cost, bounds[:, i], color=BLUE, label="Optimal EP")
        ax.plot(cost, np.array(normal)[:, i], color=GREEN, ls="--", label="Normal oscillator")
        callout(ax, point["entropy"], data[reference], f"{data[reference]:.3f}",
                (-8, 16) if i == 0 else (-29, 18), BLUE)
    snr.set(ylim=(.2, 2.15))
    path.set(ylim=(-.1, 3.15), yticks=np.arange(0, 3.1, .5))
    path.plot(cost, tilted, color=RED, label="Misoriented EP")
    path.text(.1, 2.76, "E = e₂ (1, −3) / √10", color=RED, weight="bold")
    path.text(.1, 2.46, "Square-root splitting", color=RED, fontsize=10)
    loss = ep.path_rate(ep.covariance(b, 0, g), tangent)
    callout(path, point["entropy"], loss, f"{loss:.2f}", (22, -10), RED)
    handles, labels = path.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(.53, .005))
    return fig


def inference_and_clock_crossover():
    data = report("03_reporters")["inference"]
    clocks_data = report("04_clocks")
    fig = Figure(figsize=(11.4, 8.7))
    section(fig, .959, "A", "Two-channel circulation and three-channel loop at one frequency")
    left = panel(fig, TOP[0], "False positives and detection power",
                 "Independent blocks, K", "Rejection (%)")
    right = panel(fig, TOP[1], "Loop calibration and blind spot",
                  "Independent blocks, K", "Rejection (%)")
    counts = data["blocks"]
    for ax in (left, right):
        ax.set(xscale="log", xlim=(14, 290))
        log_axis(ax.xaxis, counts)
        ax.axhline(100*data["alpha"], color=SLATE, ls="--", lw=1.2, label="Nominal 5%")
    left.set(ylim=(0, 106), yticks=range(0, 101, 20))
    right.set(ylim=(0, 10), yticks=range(0, 11, 2))
    for ax, key, label, marker, color in (
        (left, "reversible_pair", "Reversible bath · pair", "s", RED),
        (left, "ring_loop", "Driven ring · loop", "o", BLUE),
        (right, "reversible_loop", "Reversible bath · loop", "o", GREEN),
        (right, "complete_loop", "Driven OU · loop", "D", PURPLE),
    ):
        ax.plot(counts, 100*np.array(data[key]), marker=marker, color=color,
                label=label, ms=6, mec="white")
    left.legend(loc="lower right", bbox_to_anchor=(1, .055), facecolor="white",
                frameon=True, edgecolor="none", framealpha=1)
    right.legend(loc="upper left")
    right.text(.03, .07, f"{data['trials']:,} trials per model", transform=right.transAxes,
               color=SLATE, fontsize=10)

    section(fig, .476, "B", "Scalar spectral peaks in finite Markov chains")
    ax = panel(fig, (.095, .097, .875, .29), "Fast and slow blocks versus uniform rotation",
               "Number of states, M", "Peak / DC power")
    rows = clocks_data["hierarchy"]
    states = [r["states"] for r in rows]
    ax.set(xlim=(1.8, 14.2), ylim=(0, 21), xticks=states, yticks=range(0, 21, 4))
    for key, label, style, color in (
        ("sector_bound", "Sector bound   csc²(π/M)", "--", SLATE),
        ("fast_slow", "Fast/slow limit   2⌊M²/4⌋ / M", "s-", GREEN),
        ("uniform", "Uniform one-way ring", "o-", BLUE),
    ):
        ax.plot(states, [r[key] for r in rows], style, label=label, color=color, ms=5)
    ax.legend(loc="upper left")
    callout(ax, 5, clocks_data["five_cycle"]["supremum"],
            "One-way 5-cycle   sup = 12/5", (-10, 34), GREEN)
    breach = clocks_data["six_state_breach"]["one_way_ratio"]
    callout(ax, 6, breach, f"One-way 6-cycle   {breach:.5f} > 3", (10, 68), RED)
    crossing = next(r for r in rows if r["uniform"] and r["uniform"] > r["fast_slow"])
    callout(ax, crossing["states"], crossing["uniform"],
            f"First crossing   {crossing['uniform']:.4f} > 5", (16, -28), BLUE)
    return fig


def emergence_and_lockin():
    data = report("06_emergence")
    fig = Figure(figsize=(12.4, 9.6))
    section(fig, .959, "A", "Collective prediction and escape from the scar state")
    prediction = data["prediction"]
    share = panel(fig, (.095, .759, .275, .116), "Stationary prediction and closure",
                  "", "Collective share")
    defect = panel(fig, (.095, .59, .275, .145), "", "Lag, τ", "Defect (nats)")
    share.set(ylim=(-.06, 1.06), yticks=[0, .5, 1])
    share.tick_params(axis="x", labelbottom=False)
    # Linear near zero, logarithmic in the tails. The closed mode is exactly zero.
    defect.set_yscale("asinh", linear_width=.000025)
    defect.set_ylim(-.000015, .1)
    log_axis(defect.yaxis, [0, .0001, .001, .01, .1])
    for ax in (share, defect):
        ax.set(xlim=(0, 8), xticks=range(9))
    lags = np.linspace(.025, 8, 320)
    sizes = sorted({row["n"] for row in prediction["sweep"]})

    def predictions(n, k):
        return [emergence.block_prediction(n, k, prediction["slow"], prediction["fast"], t)
                for t in lags]

    # The collective share depends on N alone at fixed lag. Only the
    # one-site defect changes with N among the three readouts shown.
    for n, color in zip(sizes, (BLUE, GREEN, RED)):
        rows = predictions(n, 1)
        share.plot(lags, [r["share"] for r in rows], color=color, label=f"N = {n}")
        defect.plot(lags, [r["closure"] for r in rows], color=color, label=f"Site, N = {n}")
    for k, label, color, style in (
        (sizes[0]//4, "Quarter block", PURPLE, "--"),
        (sizes[0], "Collective", SLATE, ":"),
    ):
        rows = predictions(sizes[0], k)
        defect.plot(lags, [r["closure"] for r in rows], color=color, ls=style, label=label)
    share.legend(loc="center left", bbox_to_anchor=(1, .5))
    defect.legend(loc="center left", bbox_to_anchor=(1, .5))

    repair = data["repair"]
    rows = repair["sweep"]
    escape = panel(fig, (.596, .59, .374, .285), "Cooperative repair and scar lock-in",
                   "Number of cells, N", "Log escape time,  (ln τesc) / N")
    counts = [row["n"] for row in rows]
    escape.set(xscale="log", xlim=(17, 24000), ylim=(.03, .17), yticks=np.arange(.04, .17, .02))
    log_axis(escape.xaxis, counts)
    barrier = repair["barrier"]
    escape.axhline(barrier, ls="--", color=SLATE, lw=1.4)
    escape.plot(counts, [row["log_mfpt_per_cell"] for row in rows], "o-", color=RED,
                ms=7, mec="white")
    escape.text(45, .043, f"Continuum barrier   ΔΦ = {barrier:.6f}", color=SLATE, weight="bold")
    low, _, high = repair["roots"]
    escape.text(260, .146, f"Scar to repair   m = {high:.2f} → {low:.2f}", weight="bold")
    escape.text(260, .127, f"At N = {counts[-1]},   ln τesc = {rows[-1]['log_mfpt']:.2f}",
                color=RED)
    last = rows[-1]["log_mfpt_per_cell"]
    callout(escape, counts[-1], last, f"{last:.6f}", (-18, 27), RED)

    section(fig, .476, "B", "Inhibitory feedback and spatial organization")
    feedback = data["feedback"]
    trace = panel(fig, (.095, .11, .374, .275), "Non-reciprocal inhibition",
                  "Time after stimulus, t", "Active fraction, m(t)")
    times = np.linspace(0, feedback["end"], round(feedback["end"]/feedback["step"])+1)
    trace.set(xlim=(-3, feedback["end"]), ylim=(-.06, .96), xticks=range(0, 181, 30))
    for name, color, y in (("pulse", GREEN, .09), ("scar", RED, .85), ("flare", BLUE, .54)):
        run = feedback["runs"][name]
        m, _ = emergence.feedback_trajectory(run["h"], run["j"], run["mu"], run["b"],
                                             run["tau"], run["initial"], times)
        trace.plot(times, m, color=color, lw=1.7)
        label = f"{name.capitalize()}   b = {run['b']:g},  τ = {run['tau']:g}"
        if name == "flare":
            label += " > 5/6"
        trace.text(35, y, label, color=color, weight="bold")

    boundary = data["boundary"]
    tasep, sim = boundary["tasep"], boundary["gillespie"]
    n = tasep["n"]
    pinned = next(row for row in boundary["sweep"] if row["n"] == n)
    density = panel(fig, (.596, .11, .374, .275), f"Tissue boundaries at N = {n}",
                    "Relative site position, i / N", "Mean occupancy, ⟨ηᵢ⟩")
    density.set(xlim=(0, 1.02), ylim=(-.06, 1.06), xticks=np.linspace(0, 1, 5))
    density.grid(False)
    sites = np.arange(1, n+1)/n
    density.plot(sites, tasep["density"], color=BLUE, label="Open TASEP  α=β=1/4")
    density.plot(sites, np.full(n, pinned["m"]/n), color=SLATE, ls="--", label="Exchange   r = 1")
    density.plot(sites, pinned["density"], color=GREEN, label="Pinned   r = 1/4")
    density.plot(np.arange(1, sim["n"]+1)/sim["n"], sim["density"], "o", color=GREEN,
                 ms=5, mfc="white", mew=1.3, label=f"Gillespie   N = {sim['n']}")
    density.legend(loc="upper left", handlelength=1.5, handletextpad=.6)
    return fig


def svg_text(figure):
    """Keep vector objects and editable text. Omit RDF and generator metadata."""
    stream = StringIO()
    figure.savefig(stream, format="svg")
    svg = stream.getvalue()
    svg = svg[svg.index("<svg "):]
    svg = re.sub(r"<metadata\b[^>]*>.*?</metadata>", "", svg, flags=re.DOTALL)
    svg = svg.replace(' version="1.1"', "").replace('id="matplotlib.axis_', 'id="axis_')
    return "\n".join(line.rstrip() for line in svg.splitlines() if line.strip()) + "\n"


def make_figures(output=Path("figures")):
    output.mkdir(exist_ok=True)
    with mpl.rc_context(STYLE):
        for index, draw in enumerate((adaptation_and_budgets, reporter_gauge_and_clocks,
                                      exceptional_point_tradeoffs, inference_and_clock_crossover,
                                      emergence_and_lockin), 1):
            path = output / f"fig{index}_{draw.__name__}.svg"
            path.write_text(svg_text(draw()), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    make_figures()
