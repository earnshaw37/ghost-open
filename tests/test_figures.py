"""Check figure inputs, deterministic rendering and standalone SVG output."""

from pathlib import Path
import re
import runpy
import xml.etree.ElementTree as ET

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm

from ghost_open import adaptation, coarse, emergence, ep, reporters


figures = runpy.run_path("scripts/make_figures.py")
report = figures["report"]
NAMES = [
    "fig1_adaptation_and_budgets.svg",
    "fig2_reporter_gauge_and_clocks.svg",
    "fig3_exceptional_point_tradeoffs.svg",
    "fig4_inference_and_clock_crossover.svg",
    "fig5_emergence_and_lockin.svg",
]


def checked_labels(path):
    svg = path.read_text(encoding="utf-8")
    root = ET.fromstring(svg)
    assert root.tag.endswith("}svg") and "viewBox" in root.attrib
    assert not re.search(r"metadata|creator|matplotlib|version=|file:|\.ttf|\.otf|"
                         r"\d{4}-\d\d-\d\d|[A-Za-z]:\\|/(?:[\w.-]+/){2,}",
                         svg.replace("http://www.w3.org/", ""), re.I)
    ids = {e.get("id") for e in root.iter() if "id" in e.attrib}
    for element in root.iter():
        assert not element.tag.endswith(("}image", "}script", "}foreignObject"))
        for key, value in element.attrib.items():
            if key.endswith("href"):
                assert value.startswith("#") and value[1:] in ids
            for target in re.findall(r"url\((.*?)\)", value):
                assert target.startswith("#") and target[1:] in ids
    return ["".join(e.itertext()) for e in root.findall(".//{*}text")]


def test_reproducible_svg(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    for directory in (first, second):
        figures["make_figures"](directory)
        assert sorted(p.name for p in directory.iterdir()) == NAMES
    for name in NAMES:
        assert (first / name).read_bytes() == (second / name).read_bytes()
        labels = checked_labels(first / name)
        # Geometry can change with the renderer. Scientific labels must agree.
        assert "A" in labels and "B" in labels
        assert labels == checked_labels(Path("figures") / name)


def test_response_and_budget_markers():
    steps, budgets = report("01_adaptation"), report("02_coarse")
    r = steps["receptor"]
    assert_allclose(adaptation.ReceptorMemory().normalized_step(r["peak_time"]), r["normalized_peak"])
    assert_allclose(adaptation.ring_response(1)[0][1], steps["six_states"]["cross_at_1"])
    # The figure shows the derivative. The report also records a finite field.
    def response(h):
        q, _, _, y = adaptation.tuned_ring(h)
        return np.full(4, .25) @ expm(.25*q) @ y

    derivative = (response(1e-5) - response(-1e-5)) / 2e-5
    assert_allclose(derivative, 5/np.sqrt(2)*np.exp(-1)*np.sin(.5))
    assert_allclose(response(.01)/.01, steps["four_states"]["cross_at_0.25_over_field"])
    assert_allclose(adaptation.Feedback(1, 10, 10, 1).areas(),
                    [steps["driven"][key] for key in ("log_area_low", "log_area_high")])
    p, c = budgets["relative_precision"], budgets["feedback"]
    assert p["optimal_count"] == coarse.optimal_count(p["bits"], p["snr"])
    for fn in (coarse.pooled, coarse.joint_budget, coarse.distributed):
        assert_allclose([fn(k, p["bits"], p["snr"]) for k in p["counts"]], p[fn.__name__])
    for key in ("distributed", "pooled"):
        trajectory, _ = coarse.feedback(c["k"], c["bits"], c["growth"], key, c["steps"])
        assert_allclose(trajectory[-1], c[key]["variance"])
    joint = np.array(figures["joint_prediction"](c))
    assert len(joint) == c["steps"] + 1 and joint[0] == 1
    # Recover the implied precision and check the joint information equation.
    j = c["growth"]**2 * joint[:-1] / (joint[1:] - 1)
    u = -np.log1p(-(j-1) / (c["k"] * joint[:-1]))
    assert_allclose(c["k"] * u + np.log(j), c["bits"] * np.log(4))


def test_loop_and_clock_markers():
    data = report("03_reporters")
    assert_allclose(reporters.reporter_ou(1, .75, (.5, 2))[2][0, 3], data["omega"])
    assert_allclose(data["path_kl_rate"], 81/70)
    raw, filtered, lagged, complete = figures["spectral_loops"](3)
    assert_allclose([raw.imag, filtered.imag], [data["ring_imag"], data["ring_filtered_imag"]])
    assert_allclose(raw/abs(raw), filtered/abs(filtered))
    assert_allclose([lagged.imag, complete.imag], 0, atol=1e-16)
    for ex in report("04_clocks")["spectral_examples"].values():
        spectrum, covariance = figures["cycle_curves"](ex, [0, ex["frequency"]], [0, .1, 2])
        assert_allclose(spectrum, [1, ex["ratio"]])
        assert_allclose(covariance[0], 1)
        assert min(covariance) < 0


def test_matched_drift_cloud_and_ep():
    data = report("05_ep")
    for row in data["sweep"]:
        b, e, g = data["b"], row["epsilon"], data["g"]
        assert_allclose(2*np.sqrt(abs(b*e)), row["splitting"])
        assert_allclose(ep.link_information(b, e, g), row["snapshot"])
        assert_allclose(ep.path_rate(ep.covariance(b, e, g)), row["path"])
    sigma, snr, rate = figures["sample_drifts"](data["g"], 4)
    bounds = np.array([ep.optimal_bounds(data["g"], s) for s in sigma])
    assert np.all(np.column_stack((snr, rate)) <= bounds + 1e-10)


def test_inference_and_clock_crossover():
    pair, calibration, hierarchy = figures["inference_and_clock_crossover"]().axes
    data = report("03_reporters")["inference"]
    for ax, keys in ((pair, ("reversible_pair", "ring_loop")),
                     (calibration, ("reversible_loop", "complete_loop"))):
        for line, key in zip(ax.lines[1:], keys):
            assert_allclose(line.get_xdata(), data["blocks"])
            assert_allclose(line.get_ydata(), 100*np.array(data[key]))
    rows = report("04_clocks")["hierarchy"]
    assert [row["states"] for row in rows] == list(range(2, 15))
    assert_allclose(hierarchy.lines[0].get_ydata(), 1/np.sin(np.pi/np.arange(2, 15))**2)
    assert_allclose(hierarchy.lines[-3].get_ydata(), [12/5])
    assert_allclose(hierarchy.lines[-2].get_ydata(), [3163954811924/1054094808425])
    assert_allclose(hierarchy.lines[-1].get_xdata(), [10])


def test_emergence_and_lockin_markers():
    data = report("06_emergence")
    share, defect, escape, trace, density = figures["emergence_and_lockin"]().axes

    def check(line, x, y):
        assert_allclose(line.get_xdata(), x)
        assert_allclose(line.get_ydata(), y)

    prediction = data["prediction"]
    rates = prediction["slow"], prediction["fast"]
    lags = share.lines[0].get_xdata()
    for i, n in enumerate((16, 256, 4096)):
        collective = [emergence.block_prediction(n, n, *rates, t) for t in lags]
        check(share.lines[i], lags, [r["collective"]/r["full"] for r in collective])
        check(defect.lines[4], lags, [r["closure"] for r in collective])
        for line, k in ((defect.lines[i], 1), (defect.lines[3], n//4)):
            check(line, lags, [emergence.block_prediction(n, k, *rates, t)["closure"]
                               for t in lags])
        for row in prediction["sweep"]:
            if row["n"] == n:
                j = np.argmin(abs(lags-row["lag"]))
                assert_allclose([lags[j], share.lines[i].get_ydata()[j],
                                 defect.lines[i].get_ydata()[j], defect.lines[3].get_ydata()[j]],
                                [row["lag"], row["single"]["share"],
                                 row["single"]["closure"], row["quarter"]["closure"]])

    repair = data["repair"]
    params = repair["h"], repair["j"], repair["mu"]
    roots, barrier = emergence.scar_barrier(*params)
    assert_allclose(roots, repair["roots"])
    assert_allclose(barrier, repair["barrier"])
    assert_allclose(escape.lines[0].get_ydata(), [barrier]*2)
    counts = np.array([row["n"] for row in repair["sweep"]])
    log_times = [emergence.log_escape_time(row["n"], row["start"], row["target"], *params)
                 for row in repair["sweep"]]
    assert_allclose(log_times, [row["log_mfpt"] for row in repair["sweep"]])
    check(escape.lines[1], counts, log_times/counts)
    check(escape.lines[2], [counts[-1]], [log_times[-1]/counts[-1]])

    feedback = data["feedback"]
    times = np.arange(0, feedback["end"]+feedback["step"]/2, feedback["step"])
    assert_allclose(feedback["hopf_tau"], 5/6)
    assert feedback["runs"]["flare"]["tau"] > feedback["hopf_tau"]
    for i, name in enumerate(("pulse", "scar", "flare")):
        run = feedback["runs"][name]
        m, _ = emergence.feedback_trajectory(run["h"], run["j"], run["mu"], run["b"],
                                             run["tau"], run["initial"], times)
        check(trace.lines[i], times, m)
        late = m[times >= feedback["late_start"]]
        assert_allclose([times[m.argmax()], m.max(), late.mean(), np.ptp(late)],
                        [run["peak_time"], run["peak_m"], run["late_mean_m"], run["late_range_m"]])

    boundary = data["boundary"]
    tasep, sim = boundary["tasep"], boundary["gillespie"]
    n = tasep["n"]
    assert n == 64 and sim["n"] == 16
    assert tasep["alpha"] == boundary["r"] == sim["q"]/sim["p"] == 1/4
    sites = np.arange(1, n+1)/n
    check(density.lines[0], sites, list(map(float, emergence.tasep_density(n, tasep["alpha"]))))
    assert_allclose(density.lines[0].get_ydata(), tasep["density"])
    for i, r in enumerate((1, boundary["r"]), 1):
        profile = emergence.exchange_law(n, n//2, r)[-1]
        check(density.lines[i], sites, list(map(float, profile)))
    pinned = next(row for row in boundary["sweep"] if row["n"] == n)
    assert_allclose(density.lines[2].get_ydata(), pinned["density"])
    args = {key: sim[key] for key in ("n", "m", "p", "q", "duration", "seed", "burn_in")}
    observed = emergence.simulate_exchange(**args)[-1]
    check(density.lines[3], np.arange(1, sim["n"]+1)/sim["n"], observed)
    assert_allclose(observed, sim["density"])
