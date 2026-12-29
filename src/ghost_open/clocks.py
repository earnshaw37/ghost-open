#!/usr/bin/env python3
"""Time-averaged telegraph targets and centered, two-sided CTMC spectra.

Generators act on columns of state values and have zero row sums. Frequencies
are angular. The PSD routines require irreducibility and a real scalar readout.
"""

from math import cos, expm1, frexp, ldexp, pi, sin, sqrt, tan, tanh
from random import Random

import numpy as np
from scipy.optimize import differential_evolution, minimize
from scipy.sparse.csgraph import connected_components
from scipy.special import expit

from ._validation import generator_matrix, real_array


def telegraph_targets(p, speed, taus):
    """Stationary means of the squared leaky integrators."""
    return p**2 + p * (1 - p) / (1 + speed * np.asarray(taus))


def telegraph_jacobian(p, speed, taus):
    """Rows correspond to targets, columns to duty and total switching rate."""
    t = np.asarray(taus)
    z = 1 + speed * t
    return np.column_stack((2 * p + (1 - 2 * p) / z, -p * (1 - p) * t / z**2))


def simulate_telegraph(p, speed, taus, duration, seed):
    """Average x_i² along one shared path using exact integrals per sojourn."""
    if not (0 < p < 1 and speed > 0 and duration > 0 and min(taus) > 0):
        raise ValueError("Use interior duty, positive rates, times and duration")
    rng = Random(seed)
    u = int(rng.random() < p)
    x = [float(u)] * len(taus)
    areas = [0.0] * len(taus)
    rates = (speed * p, speed * (1 - p))
    # Stationary input. Filter initialization errors decay by at least exp(-32).
    for record, horizon in ((False, 32 * max(taus)), (True, duration)):
        remaining = horizon
        while remaining > 0:
            dt = min(remaining, rng.expovariate(rates[u]))
            for i, tau in enumerate(taus):
                delta = x[i] - u
                loss = -expm1(-dt / tau)
                if record:
                    areas[i] += u * dt + tau * delta * loss * (
                        2 * u + delta * (1 - loss / 2)
                    )
                x[i] -= delta * loss
            remaining -= dt
            if remaining > 0:
                u = 1 - u
        # At the burn-in boundary the residual holding time is exponential.
    return np.asarray(areas) / duration


def _stationary(q):
    q = generator_matrix(q)
    if connected_components(q > 0, connection="strong", return_labels=False) != 1:
        raise ValueError("an irreducible row generator is required")
    a = q.T.copy()
    a[-1] = 1.0
    prob = np.linalg.solve(a, np.eye(len(q))[-1])
    if not np.isfinite(prob).all() or np.any(prob <= 0):
        raise ValueError("row generator must have a strictly positive stationary law")
    return q, prob


def stationary(q):
    """Normalized stationary probabilities of an irreducible row generator."""
    return _stationary(q)[1]


def scalar_psd(q, u, omega):
    """Independent resolvent evaluation, including the centered DC limit."""
    q, prob = _stationary(q)
    g = np.asarray(u) - prob @ u
    if len(q) == 1:
        return 0.0
    # Lift the constant eigenvalue without changing the centered subspace.
    operator = 1j * omega * np.eye(len(q)) - q - q.trace() * prob[None, :]
    return float(2 * np.real((prob * g) @ np.linalg.solve(operator, g)))


def ring_generator(states, affinity):
    """Uniform bidirectional ring with unit exit rates and signed cycle affinity."""
    if states < 3:
        raise ValueError("A bidirectional simple cycle needs at least three states")
    shift = np.roll(np.eye(states), 1, axis=1)
    a = affinity / states
    return expit(a) * shift + expit(-a) * shift.T - np.eye(states)


def ring_mode_peak(states, affinity, k=1):
    """Return absolute oscillation/decay ratio and global peak frequency."""
    if not 1 <= k < states:
        raise ValueError("Select a nonconstant Fourier mode")
    angle = pi * min(k, states - k) / states
    decay = 2 * sin(angle) ** 2
    ratio = 0.0 if 2 * k == states else abs(tanh(affinity / (2 * states))) / tan(angle)
    # Round only machine-level ambiguity at the quartically flat boundary.
    excess = 3 * ratio**2 - 1
    if excess <= 8 * np.finfo(float).eps:
        return ratio, 0.0
    h = sqrt(1 + ratio**2)
    return ratio, decay * sqrt(h * excess / (2 * ratio + h))


def cycle_generator(exits, affinity=np.inf):
    """Cycle with arbitrary exit rates and shared clockwise probability."""
    rates = real_array(exits, "exit rates")
    if rates.ndim != 1 or len(rates) < 3 or np.any(rates <= 0) or np.isnan(affinity):
        raise ValueError("a cycle needs at least three positive rates and a defined affinity")
    return rates[:, None] * ring_generator(len(rates), affinity)


def fast_slow_limit(states):
    """Optimal separated-block quotient, sharp for one-way cycles through five."""
    if not isinstance(states, (int, np.integer)) or states < 2:
        raise ValueError("need at least two states")
    m = int(states)
    return 2*(m*m // 4)/m


def uniform_ring_supremum(states):
    """One-way ring, optimized over frequency and real scalar readouts."""
    if not isinstance(states, (int, np.integer)) or states < 3:
        raise ValueError("need at least three ring states")
    if states == 3:
        return 1.0
    angle = pi/states
    return 1/(8*cos(angle)*sin(angle/2)**2)


def _clock_hierarchy():
    return [
        {"states": m, "sector_bound": 1/sin(pi/m)**2, "fast_slow": fast_slow_limit(m),
         "uniform": uniform_ring_supremum(m) if m >= 3 else None}
        for m in range(2, 15)
    ]


def six_state_breach():
    """Compare the same centered signed readout with and without a shortcut."""
    exits = [14280, 4998, 119, 4998, 14280, 2]
    readout = [14280, 4998, 0, -4998, -14280, 0]
    frequency, shortcut = 714, 6
    q = cycle_generator(exits)

    def ratio():
        return scalar_psd(q, readout, frequency)/scalar_psd(q, readout, 0)

    one_way = ratio()
    q[4, 5] -= shortcut
    q[4, 0] = shortcut
    return {
        "exits": exits, "readout": readout, "frequency": frequency,
        "shortcut_5_to_1": shortcut, "ratio": ratio(), "one_way_ratio": one_way,
    }


def bipolar_peak(fast, slow=1.0, affinity=np.inf, chord=0.0):
    """Global peak for (+1,0,-1,0) with alternating exits and optional chords.

    Each opposite-state pair has symmetric jump rate chord in each direction.
    The cycle affinity applies to the four perimeter edges.
    """
    if not (np.isfinite([fast, slow, chord]).all() and fast >= slow > 0
            and chord >= 0 and not np.isnan(affinity)):
        raise ValueError("require fast >= slow > 0, nonnegative chord and defined affinity")
    # In units of a = fast + 2*chord let h = d/a, k = det/(ad) - 1.
    # Solve for omega²/det so even well separated exits avoid squaring det.
    fast, slow, chord = map(float, (fast, slow, chord))
    scale_a, scale_d = max(fast, chord), max(slow, chord)
    a = fast / scale_a + 2 * (chord / scale_a)
    d = slow / scale_d + 2 * (chord / scale_d)
    h = (scale_d / scale_a) * (d / a)
    k = (fast / scale_a) * (slow / scale_d) * tanh(affinity / 8)**2 / (a*d)
    gap = k * (1 + 2*h) - h*h
    if gap <= 0:
        return 0.0, 1.0
    p = h * (1 + k)
    root = gap / (p + sqrt(p*p + (1 + k)*gap))
    omega = sqrt(scale_a) * sqrt(scale_d) * sqrt(a*d*(1 + k)*root)
    # At an interior maximum the ratio equals the ratio of the derivatives.
    return omega, (1 + k) / (1 + h*h - 2*h*k + 2*p*root)


def erlang_ratio(b, x):
    """Unipolar four-cycle PSD/DC for b=K/r and x=(omega/r)^2."""
    if not np.isfinite(b) or b <= 0 or not np.isfinite(x) or x < 0:
        raise ValueError("require finite b > 0 and squared frequency x >= 0")
    # Scale the rate and frequency polynomials before evaluating them.
    b, x = float(b), float(x)
    r = 1 / max(1, b)
    k = b * r
    c = (3*k + r)**2
    linear = 3*k*k - 2*k*r + 3*r*r
    quadratic = k*k + 3*r*r
    if x <= 1:
        h = c + x * (linear + x * (quadratic + r*r*x))
        return c * (x*x + 3*x + 6) / (6*h)
    y = 1 / x
    h = (x*r)*r + quadratic + y * (linear + y*c)
    return (c / 6) * (1 + 3*y + 6*y*y) / h


def three_state_generator(rates):
    """Order: 01, 12, 20 (clockwise), then 10, 21, 02 (reverse)."""
    a, b, c, d, e, f = rates
    return np.array([[-a - f, a, f], [d, -d - b, b], [c, e, -c - e]], dtype=float)


def _geometry(q):
    """Stationary law and determinant of the centered decay and symmetric parts."""
    a, b, c = q[0, 1], q[1, 2], q[2, 0]
    d, e, f = q[1, 0], q[2, 1], q[0, 2]
    minors = np.array([d * (c + e) + b * c, a * (c + e) + e * f, f * (b + d) + a * b])
    # Each minor sums the tree weights into one state. All three must be reachable.
    if np.any(minors <= 0):
        raise ValueError("an irreducible three-state row generator is required")
    det = minors.sum()
    prob = minors / det
    product = prob.prod()
    if product <= 0:
        raise ValueError("row generator must have a strictly positive stationary law")
    weights = (
        (prob[0] * a + prob[1] * d) / 2,
        (prob[1] * b + prob[2] * e) / 2,
        (prob[2] * c + prob[0] * f) / 2,
    )
    l, h, r = weights
    sym_det = (l * h + h * r + r * l) / product
    if not np.isfinite(sym_det) or sym_det <= 0:
        raise ValueError("centered symmetric determinant must be positive")
    return prob, weights, det, sym_det


def _peak(det, trace, d, complement):
    """Maximize (det²+C x)/(det²+B x+x²) over x=omega²>=0."""
    c = det * d / complement
    b = trace**2 - 2 * det
    if c <= b:
        return 0.0, 1.0
    x = (c - b) / (1 + sqrt(1 + c * (c - b) / det**2))
    return sqrt(x), float((det**2 + c * x) / (det**2 + (b + x) * x))


def three_state_peak(q, u=None):
    """Frequency and PSD/DC at the global maximum. Omit u to optimize readout."""
    q = generator_matrix(q)
    if q.shape != (3, 3):
        raise ValueError("three_state_peak requires a (3, 3) row generator")
    # An exact power-of-two rescaling keeps the fastest exit rate near one
    # before squaring determinants, without rounding the input rates.
    _, exponent = frexp(-q.diagonal().min())
    scale = ldexp(1.0, exponent - 1)
    frequency, ratio = _normalized_peak(q / scale, u)
    return scale * frequency, ratio


def _normalized_peak(q, u):
    prob, weights, det, sym_det = _geometry(q)
    trace = -q.trace()
    if u is None:
        fast = (trace + sqrt(max(0.0, trace**2 - 4 * sym_det))) / 2
        return _peak(det, trace, fast, sym_det / fast)
    a, b, c = u
    w = ((a - b) ** 2, (b - c) ** 2, (c - a) ** 2)
    v = prob[0] * prob[1] * w[0] + prob[1] * prob[2] * w[1] + prob[2] * prob[0] * w[2]
    if v == 0:
        raise ValueError("A constant readout has zero centered spectrum")
    d = sum(weight * diff for weight, diff in zip(weights, w)) / v
    return _peak(det, trace, d, trace - d)


def three_state_search(seed=404, count=2048):
    """Random scan, analytic readout maximization and joint numerical search."""
    rng = np.random.default_rng(seed)
    random_ratios = []
    optimal_ratios = []
    for _ in range(count):
        q = three_state_generator(10 ** rng.uniform(-3, 3, 6))
        u = rng.normal(size=3)
        random_ratios.append(three_state_peak(q, u)[1])
        optimal_ratios.append(three_state_peak(q)[1])

    # Scaling all rates only moves the peak in frequency. Fix q01=1.
    # Offset and gain leave ratios invariant, so one angle spans all readouts.
    def unpack(z):
        rates = np.r_[1.0, 10 ** z[:5]]
        u = [cos(z[5]), sin(z[5]), 0.0]
        return rates, u

    def cost(z):
        rates, u = unpack(z)
        return -three_state_peak(three_state_generator(rates), u)[1]

    fit = differential_evolution(
        cost, [(-3, 3)] * 5 + [(0, pi)], seed=seed, popsize=10, maxiter=70,
        tol=1e-8, polish=False,
    )
    rates, u = unpack(fit.x)
    q = three_state_generator(rates)
    frequency, ratio = three_state_peak(q, u)
    return {
        "seed": seed, "random_chains": count,
        "random_readout_peaks": sum(r > 1 for r in random_ratios),
        "random_readout_max": max(random_ratios),
        "optimized_readout_peaks": sum(r > 1 for r in optimal_ratios),
        "optimized_readout_max": max(optimal_ratios),
        "joint_search_rates": rates.tolist(), "joint_search_readout": u,
        "joint_search_frequency": frequency, "joint_search_ratio": ratio,
        "joint_search_resolvent_ratio": scalar_psd(q, u, frequency) / scalar_psd(q, u, 0),
    }


def _readout_operators(log_rates, states):
    """Energy matrices for batches of generators at unit frequency."""
    rates = 10.0 ** np.atleast_2d(log_rates)
    n = states - 1
    q = np.zeros((len(rates), states, states))
    q[:, ~np.eye(states, dtype=bool)] = rates
    q[:, np.arange(states), np.arange(states)] = -q.sum(axis=2)
    system = q.transpose(0, 2, 1).copy()
    system[:, -1] = 1
    prob = np.linalg.solve(system, np.eye(states)[None, :, -1:])[..., 0]

    # Ground the DC potential at the last state. S(0)/2 = hᵀ D h for u = -Q h.
    flow = -prob[:, :, None] * q
    d = (flow + flow.transpose(0, 2, 1))[:, :n, :n] / 2
    # In the quotient by constants, the frequency-one potential is T h.
    l = q[:, -1:, :n] - q[:, :n, :n]
    t = np.linalg.solve(l + 1j * np.eye(n), l)
    root = np.linalg.cholesky(d)
    v = np.linalg.solve(root, np.eye(n)[None]).transpose(0, 2, 1)
    a = root.transpose(0, 2, 1) @ t @ v
    return (a.conj().transpose(0, 2, 1) @ a).real, v, q


def _four_operators(log_rates):
    return _readout_operators(log_rates, 4)


def _rate_search(states, seed, starts, generations, log_limit, popsize):
    """Fix omega=1 and maximize over readouts for each unrestricted rate vector."""
    n = states - 1
    dimensions = states * n

    def cost(population):
        a, _, _ = _readout_operators(population.T, states)
        return -np.linalg.eigvalsh(a)[:, -1]

    winners = []
    for i in range(starts):
        fit = differential_evolution(
            cost, [(-log_limit, log_limit)] * dimensions, seed=seed + i,
            popsize=popsize, maxiter=generations,
            tol=1e-8, polish=False, updating="deferred", vectorized=True,
        )
        winners.append(fit)
    best = min(winners, key=lambda fit: fit.fun)
    return {
        "seed": seed, "starts": starts, "population": popsize * dimensions,
        "max_generations": generations, "log10_rate_bounds": [-log_limit, log_limit],
        "best_per_start": [float(-fit.fun) for fit in winners],
        **_search_witness(best, states),
    }


def _search_witness(fit, states):
    a, v, q = _readout_operators(fit.x, states)
    h = v[0] @ np.linalg.eigh(a[0])[1][:, -1]
    u = -q[0, :, :-1] @ h
    u /= u[np.abs(u).argmax()]
    return {
        "generator": q[0].tolist(), "readout": u.tolist(), "frequency": 1.0,
        "ratio": float(-fit.fun),
        "resolvent_ratio": scalar_psd(q[0], u, 1) / scalar_psd(q[0], u, 0),
    }


def four_state_search(seed=444, starts=4):
    """Independent differential evolutions over all 12 positive rates."""
    return _rate_search(4, seed, starts, 150, 5, 6)


def five_state_search(seed=555, starts=4):
    """Independent differential evolutions over all 20 positive rates."""
    return _rate_search(5, seed, starts, 140, 7, 3)


def _five_scan(seed=559, count=12_000):
    """Optimize the readout on dense and sparse chains with a directed backbone."""
    rng = np.random.default_rng(seed)
    edges = ~np.eye(5, dtype=bool)
    cycle = np.roll(np.eye(5, dtype=bool), 1, axis=1)
    result = {"seed": seed, "per_ensemble": count, "log10_rate_bounds": [-2, 2]}
    for label in ("dense", "sparse"):
        logs = rng.uniform(-2, 2, (count, 20))
        if label == "sparse":
            # -inf denotes an absent edge. Every cycle edge stays positive.
            keep = (rng.random(logs.shape) < .2) | cycle[edges]
            logs[~keep] = -np.inf
        forms, _, _ = _readout_operators(logs, 5)
        result[label + "_max"] = float(np.linalg.eigvalsh(forms)[:, -1].max())
    return result


def _five_local_search(seed=59):
    """Start near a cycle, allowing all twenty rates to move independently."""
    rng = np.random.default_rng(seed)
    edges = ~np.eye(5, dtype=bool)
    cycle = np.roll(np.eye(5, dtype=bool), 1, axis=1)
    low, high = -9, 4
    step = 1e-3
    offsets = step*np.eye(20)

    def objective(x):
        # Central differences on the smooth extension outside the search box.
        logs = np.vstack([x, x-offsets, x+offsets])
        values = -np.linalg.eigvalsh(_readout_operators(logs, 5)[0])[:, -1]
        return values[0], (values[21:]-values[1:21])/(2*step)

    fits = []
    for _ in range(3):
        x = rng.uniform(-5, -3, (5, 5))
        x[cycle] = [-1, 1, -1, 1, 1] + rng.normal(0, .2, 5)
        fits.append(minimize(
            objective, x[edges], method="L-BFGS-B", jac=True, bounds=[(low, high)]*20,
            options={"gtol": 1e-9, "ftol": 1e-13, "maxiter": 100},
        ))
    best = min(fits, key=lambda fit: fit.fun)
    return {
        "seed": seed, "log10_rate_bounds": [low, high], "starts": len(fits),
        "best_per_start": [float(-fit.fun) for fit in fits],
        "max_off_cycle_rate": float(10**best.x[~cycle[edges]].max()),
        **_search_witness(best, 5),
    }


def five_cycle_powers(exits, f, omega):
    """DC, real and imaginary difference energies per flux for g_i = k_i f_i."""
    k = real_array(exits, "exits")
    f = real_array(f, "centered forcing")
    if k.shape != (5,) or np.any(k <= 0) or not np.isfinite(omega) or omega <= 0:
        raise ValueError("require five positive exits and positive frequency")
    if f.shape != (5,) or not f.any() or abs(f.sum()) > 1e-13*np.max(abs(f)):
        raise ValueError("require a nonzero five-vector with zero sum")
    lap = np.eye(5) - np.roll(np.eye(5), 1, axis=1)
    h = np.linalg.solve(lap + 1j*np.diag(omega/k), f)
    dx, dy = lap @ h.real, lap @ h.imag
    return float(f @ f), float(dx @ dx), float(dy @ dy)


def _five_approach():
    rows = []
    for b in (10, 100, 10_000, 1_000_000):
        dc, dx, dy = five_cycle_powers([1, b, 1, b, 2*b], [-1, -6, -1, 4, 4], sqrt(b))
        rows.append({"b": b, "ratio": (dx+dy)/dc, "imaginary_power_per_flux": dy,
                     "strengthened_gap_per_flux": 12*dc - 5*dx - 6*dy})
    return {"supremum": fast_slow_limit(5), "approach": rows}


def _spectral_examples():
    """One-way cycles evaluated at specified frequencies, including two witnesses."""
    examples = {}

    def record(name, exits, readout, frequency):
        q = cycle_generator(exits)
        examples[name] = {
            "exits": exits, "readout": readout, "frequency": frequency,
            "ratio": scalar_psd(q, readout, frequency) / scalar_psd(q, readout, 0),
        }

    three = [1, 1, 100]
    u = [0, 0, 1]
    record("three", three, u, three_state_peak(cycle_generator(three), u)[0])
    pulse = [1, 0, -1, 0]
    record("uniform", [1] * 4, pulse, ring_mode_peak(4, np.inf)[1])
    record("erlang", [100, 1, 1, 1], [1, 0, 0, 0], 6.0)
    record("bipolar", [100, 1, 100, 1], pulse, bipolar_peak(100)[0])
    record("five", [1, 100, 1, 100, 200], [-1, -600, -1, 400, 800], 10.0)
    return examples


def _bipolar_limits():
    rows = []
    for affinity in (4, 12, np.inf):
        for b in (10, 1000, 100_000):
            w, ratio = bipolar_peak(b, affinity=affinity)
            rows.append({
                "affinity": affinity if np.isfinite(affinity) else "one-way",
                "fast": b, "slow": 1, "peak_frequency": w, "peak_ratio": ratio,
                "supremum": 1 + tanh(affinity / 8)**2,
            })
    return rows


def _telegraph_experiment(speed):
    p, taus, duration = 0.4, (0.25, 3.0), 10_000
    dp, ds = 0.05, speed * 0.2

    def replicate(duty, rate):
        return np.array([
            simulate_telegraph(duty, rate, taus, duration, seed) for seed in range(410, 418)
        ])

    def finite_difference(means):
        jac = np.column_stack([
            (means(p + dp, speed) - means(p - dp, speed)) / (2 * dp),
            (means(p, speed + ds) - means(p, speed - ds)) / (2 * ds),
        ])
        return float(np.linalg.det(jac))

    samples = replicate(p, speed)
    return {
        "speed": speed, "duty": p, "taus": list(taus), "duration": duration,
        "replicates": len(samples), "exact": telegraph_targets(p, speed, taus).tolist(),
        "simulated": samples.mean(axis=0).tolist(),
        "standard_errors": (samples.std(axis=0, ddof=1) / sqrt(len(samples))).tolist(),
        "jacobian_det": float(np.linalg.det(telegraph_jacobian(p, speed, taus))),
        "exact_difference_det": finite_difference(lambda d, s: telegraph_targets(d, s, taus)),
        "simulated_difference_det": finite_difference(lambda d, s: replicate(d, s).mean(axis=0)),
    }


def experiment():
    """Deterministic numerical checks for investigation 4."""
    q = three_state_generator([3, 3, 12, 1, 4, 1])
    u = [1, 1, -8]
    frequency, ratio = three_state_peak(q, u)
    approach = []
    for b in (10, 1000, 100_000):
        back = 0.5 / b
        forward = 1 - back
        chain = three_state_generator([forward, forward, b * forward, back, b * back, back])
        approach.append({"b": b, "peak_ratio": three_state_peak(chain, [1, 1, 0])[1]})
    return {
        "telegraph": [_telegraph_experiment(speed) for speed in (1, 4)],
        "four_state_threshold": float(4 * np.log(2 + sqrt(3))),
        "counterexample_frequency": frequency, "counterexample_ratio": ratio,
        "counterexample_resolvent_ratio": scalar_psd(q, u, frequency) / scalar_psd(q, u, 0),
        "three_state_search": three_state_search(),
        "four_state_search": four_state_search(),
        "five_state_search": five_state_search(),
        "five_state_scan": _five_scan(),
        "five_state_local_search": _five_local_search(),
        "five_cycle": _five_approach(),
        "six_state_breach": six_state_breach(),
        "hierarchy": _clock_hierarchy(),
        "spectral_examples": _spectral_examples(),
        "bipolar_approach": _bipolar_limits(),
        "four_state_comparison": {
            "uniform_supremum": (1 + sqrt(2)) / 2,
            "erlang_fast_limit": 1.5,
            "erlang_optimal_fast": 53 + 64 * sqrt(6) / 3,
            "erlang_optimal_frequency": sqrt(18 + 8 * sqrt(6)),
            "erlang_max": 16 / 15 + 8 * sqrt(6) / 45,
            "universal_supremum": 2,
        },
        "approach_to_bound": approach,
    }
