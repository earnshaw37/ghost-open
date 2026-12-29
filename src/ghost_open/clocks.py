#!/usr/bin/env python3
"""Time-averaged telegraph targets and centered, two-sided CTMC spectra.

Generators act on columns of state values and have zero row sums. Frequencies
are angular. The PSD routines require irreducibility and a real scalar readout.
"""

from math import cos, expm1, frexp, ldexp, pi, sin, sqrt, tan, tanh
from random import Random

import numpy as np
from scipy.optimize import differential_evolution
from scipy.sparse.csgraph import connected_components
from scipy.special import expit

from ._validation import generator_matrix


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
        "approach_to_bound": approach,
    }
