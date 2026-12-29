#!/usr/bin/env python3
"""Deterministic checks of the feedback integral and step-response bounds.

Every jump generator in this module acts on observables as a row generator.
Fields are dimensionless h = beta*s and entropy rates are in units of k_B.
"""

from dataclasses import dataclass
from math import atanh, exp, hypot, isfinite, log, log1p, pi, sqrt, tanh

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm, solve_continuous_lyapunov


def _integral(function, lower, upper):
    value, _ = quad(function, lower, upper, epsabs=1e-10, epsrel=1e-11, limit=250)
    return value


@dataclass(frozen=True)
class Feedback:
    """Two even OU coordinates with independent noises of variance rate 2."""

    a: float
    b: float
    c: float
    d: float

    def __post_init__(self):
        if not all(map(isfinite, (self.a, self.b, self.c, self.d))):
            raise ValueError("finite rates required")
        if self.a <= 0 or self.d < 0 or self.determinant <= 0:
            raise ValueError("require a > 0, d >= 0 and ad + bc > 0")

    @property
    def gain(self):
        return self.b * self.c

    @property
    def determinant(self):
        return self.a * self.d + self.gain

    @property
    def crossing(self):
        """Unity sensitivity frequency for a nonzero loop gain."""
        if self.gain == 0:
            raise ValueError("unity sensitivity at every frequency")
        return sqrt(self.a * self.d + self.gain / 2)

    def denominator(self, omega):
        return (self.determinant - omega**2)**2 + ((self.a + self.d) * omega)**2

    def power(self, omega):
        """Power ratio for additive noise at the first coordinate only."""
        return (self.a**2 + omega**2) * (self.d**2 + omega**2) / self.denominator(omega)

    def excess(self, omega):
        # Avoid subtraction of almost equal powers in the high-frequency tail.
        return self.gain * (2 * (omega**2 - self.a * self.d) - self.gain) / self.denominator(omega)

    def log_sensitivity(self, omega):
        ratio = self.power(omega)
        if ratio == 0:
            return -float("inf")
        return log(ratio) / 2 if ratio < 0.5 else log1p(self.excess(omega)) / 2

    def areas(self):
        if self.gain == 0:
            return 0.0, 0.0
        return (_integral(self.log_sensitivity, 0, self.crossing),
                _integral(self.log_sensitivity, self.crossing, np.inf))

    def high_band_excess(self):
        """Extra variance above the crossing for a white input of two-sided PSD 2."""
        def integrand(omega):
            return 2 * self.excess(omega) / (pi * (omega**2 + self.a**2))

        return 0.0 if self.gain == 0 else _integral(integrand, self.crossing, np.inf)

    def peak_frequency(self):
        if self.gain <= 0:
            return 0.0
        return sqrt(self.crossing**2 + sqrt(self.denominator(self.crossing)))

    def intrinsic_psd(self, omega):
        return 2 * (omega**2 + self.d**2 + self.b**2) / self.denominator(omega)

    @property
    def entropy_rate(self):
        return (self.b + self.c)**2 / (self.a + self.d)

    def covariance(self):
        decay = np.array([[self.a, self.b], [-self.c, self.d]])
        return solve_continuous_lyapunov(decay, 2 * np.eye(2))


def unstable_plant_area():
    """L=4/((s-1)(s+2)). The positive Bode integral is pi."""
    def integrand(omega):
        return 0.5 * log1p(8 * omega**2 / ((2 - omega**2)**2 + omega**2))

    return _integral(integrand, 0, np.inf)


@dataclass(frozen=True)
class ReceptorMemory:
    """A reversible binary receptor coupled to a slower binary memory."""

    receptor_rate: float = 1.0
    memory_rate: float = 1e-4
    correlation: float = sqrt(0.5)

    def __post_init__(self):
        if not (0 < self.correlation < 1 and 0 < self.receptor_rate < np.inf
                and 0 < self.memory_rate < np.inf):
            raise ValueError("require positive finite rates and correlation in (0,1)")

    def modes(self, field=0.0):
        r, m, tau = self.receptor_rate, self.memory_rate, self.correlation
        j = atanh(tau)
        v = (tanh(field + j) - tanh(field - j)) / 2
        gap = hypot(r - m, 2 * sqrt(r * m * tau * v))
        fast = (r + m + gap) / 2
        slow = r * m * (1 - tau * v) / fast
        return slow, fast

    def peak_time(self):
        slow, fast = self.modes()
        return log(fast / slow) / (fast - slow)

    def normalized_step(self, time):
        slow, fast = self.modes()
        tau = self.correlation
        return (self.receptor_rate * tau * sqrt(1 - tau**2)
                * (exp(-slow * time) - exp(-fast * time)) / (fast - slow))

    def finite_step(self, time, field):
        """Unnormalized mean of receptor minus memory/correlation."""
        slow, fast = self.modes(field)
        j = atanh(self.correlation)
        u = (tanh(field + j) + tanh(field - j)) / 2
        kernel = (time * exp(-slow * time) if fast == slow else
                  (exp(-slow * time) - exp(-fast * time)) / (fast - slow))
        return self.receptor_rate * u * kernel


def _generator(off_diagonal):
    return off_diagonal - np.diag(off_diagonal.sum(axis=1))


def active_rings(field=0.0, speed=1e-4, bridge=1e-3):
    """Two driven three-cycles with symmetric field splitting and a common input.

    Returns the row generator at field, the zero-field probabilities and the
    two normalized, zero-field centered observables.
    """
    if speed <= 0 or bridge <= 0:
        raise ValueError("strictly positive speed and bridge rate required")
    delta = 1 / 48**2
    mu = np.array([(1 - delta) / 2, (1 - delta) / 2, delta])
    u = np.array([1., -1., 0.]) / sqrt(1 - delta)
    v = np.array([delta, delta, delta - 1]) / sqrt(delta * (1 - delta))
    coefficient = 767 / 64
    xi = 2 / (coefficient + sqrt(coefficient**2 - 4))
    x = np.tile((xi * u + v) / hypot(xi, 1), 2)
    y = np.concatenate((u, -u))
    rates = np.zeros((6, 6))
    for offset, scale in ((0, 1.0), (3, speed)):
        for i, mass in enumerate(mu):
            rate = scale * (1 - delta) / (24 * mass)
            rates[offset + i, offset + (i + 1) % 3] = 7 * rate
            rates[offset + i, offset + (i - 1) % 3] = rate
    rates[0, 3] = rates[3, 0] = bridge
    rates *= np.exp(field * (x[None, :] - x[:, None]) / 2)
    return _generator(rates), np.tile(mu / 2, 2), x, y


def ring_response(time):
    """Compute the generator derivative and solve the stationary response."""
    q, mass, x, y = active_rings()
    derivative = _generator(q * (x[None, :] - x[:, None]) / 2)
    # Adding the stationary projector fixes the zero-sum convention.
    stationary = np.linalg.solve(np.ones_like(q) * mass[:, None] - q.T, derivative.T @ mass)
    response = stationary - expm(time * q.T) @ stationary
    readouts = np.array([x, y])
    return readouts @ response, readouts @ stationary


def tuned_ring(field=0.0):
    """A separate four-cycle with field-dependent symmetric rate prefactors."""
    if abs(field) >= 0.04:
        raise ValueError("the construction uses |field| < 0.04")
    u = sqrt(2) * np.array([1., 0., -1., 0.])
    v = sqrt(2) * np.array([0., 1., 0., -1.])
    w = np.array([1., -1., 1., -1.])
    x, y = (u + w) / sqrt(2), (u - w) / sqrt(2)
    mass = (1 + 5 * field * v) / 4
    rates = np.zeros((4, 4))
    for i in range(4):
        j = (i + 1) % 4
        ratio = 3 * exp(field * (x[j] - x[i]))
        rates[j, i] = 0.5 / (mass[i] * ratio - mass[j])
        rates[i, j] = ratio * rates[j, i]
    return _generator(rates), mass, x, y


def jump_entropy_rate(q, mass):
    flow = mass[:, None] * q
    i, j = np.triu_indices(len(mass), k=1)
    mask = (flow[i, j] > 0) | (flow[j, i] > 0)
    forward, backward = flow[i[mask], j[mask]], flow[j[mask], i[mask]]
    if np.any(forward == 0) or np.any(backward == 0):
        return float("inf")
    return float((forward - backward) @ np.log(forward / backward))


def experiment():
    """Small deterministic report. Numerical integrals cover [0, infinity)."""
    report = {"unstable_open_loop_area": unstable_plant_area()}
    for name, loop in (("passive", Feedback(1, 0.5, -0.5, 1)),
                       ("driven", Feedback(1, 10, 10, 1))):
        low, high = loop.areas()
        peak = loop.peak_frequency()
        report[name] = {
            "log_area_low": low,
            "log_area_high": high,
            "log_area_total": low + high,
            "crossing": loop.crossing,
            "power_dc": loop.power(0),
            "power_peak": loop.power(peak),
            "peak_frequency": peak,
            "extra_input_variance_high": loop.high_band_excess(),
            "intrinsic_variance": float(loop.covariance()[0, 0]),
            "entropy_rate_over_kB": loop.entropy_rate,
        }
    receptor = ReceptorMemory()
    peak = receptor.peak_time()
    report["receptor"] = {"peak_time": peak, "normalized_peak": receptor.normalized_step(peak)}
    q, mass, _, _ = active_rings()
    response, dc = ring_response(1.0)
    report["six_states"] = {
        "self_at_0.01": float(ring_response(0.01)[0][0]),
        "cross_at_1": float(response[1]),
        "self_dc": float(dc[0]),
        "cross_dc": float(dc[1]),
        "entropy_rate_over_kB": jump_entropy_rate(q, mass),
    }
    q, mass, x, y = tuned_ring(0.01)
    transient = np.full(4, 0.25) @ expm(0.25 * q)
    report["four_states"] = {
        "self_at_0.25_over_field": float(transient @ x / 0.01),
        "cross_at_0.25_over_field": float(transient @ y / 0.01),
        "entropy_rate_over_kB": jump_entropy_rate(q, mass),
    }
    return report
