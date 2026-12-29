#!/usr/bin/env python3
"""Exceptional-point sensing with whitened diffusion and two even variables.

The noise increment covariance is 2 I dt. A drift tangent is the derivative
with respect to the physical parameter, in the same whitened coordinates.
"""

from math import pi

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm_frechet

from ._validation import covariance_matrix, stable_drift

LINK = np.array([[0., 0.], [1., 0.]])


def sensor(b: float, epsilon: float, g: float = 1.) -> np.ndarray:
    """A lower link epsilon unfolds the defective matrix at epsilon=0, b != 0."""
    if not (g > 0 and g*g > b*epsilon):
        raise ValueError("stationarity requires g > 0 and g² > b epsilon")
    return np.array([[-g, b], [epsilon, -g]], dtype=float)


def covariance(b: float, epsilon: float, g: float = 1.) -> np.ndarray:
    """Closed-form Lyapunov solution."""
    sensor(b, epsilon, g)
    s = (b + epsilon) / (2 * (g*g - b*epsilon))
    return np.array([[(1+b*s)/g, s], [s, (1+epsilon*s)/g]])


def covariance_tangent(b: float, epsilon: float, g: float = 1.) -> np.ndarray:
    """Derivative with respect to the lower link at fixed b,g."""
    s = covariance(b, epsilon, g)[0, 1]
    ds = (g*g + b*b) / (2 * (g*g - b*epsilon)**2)
    return np.array([[b*ds/g, ds], [ds, (s + epsilon*ds)/g]])


def snapshot_information(cov: np.ndarray, derivative: np.ndarray) -> float:
    """Fisher information in one zero-mean stationary snapshot."""
    cov = covariance_matrix(cov)
    scaled = np.linalg.solve(cov, derivative)
    return float(np.trace(scaled @ scaled) / 2)


def link_information(b: float, epsilon: float, g: float = 1.) -> float:
    """Explicit scalar form of the stationary covariance information."""
    sensor(b, epsilon, g)
    delta = g*g - b*epsilon
    d = 4*g*g + (b-epsilon)**2
    trace = b/delta - 2*(b-epsilon)/d
    return 0.5*trace**2 + (b*b + g*g)/(delta*d)


def entropy(b: float, epsilon: float, g: float = 1.) -> float:
    """Steady entropy production in units of Boltzmann's constant per time."""
    sensor(b, epsilon, g)
    return (b - epsilon)**2 / (2*g)


def mean_snr2(a: np.ndarray, cov: np.ndarray, force: np.ndarray,
              readout: np.ndarray | None = None) -> float:
    """Squared snapshot SNR under constant forcing, optimal if readout omitted."""
    a, _ = stable_drift(a)
    cov = covariance_matrix(cov, shape=a.shape)
    shift = np.linalg.solve(-a, force)
    if readout is None:
        return float(shift @ np.linalg.solve(cov, shift))
    return float((readout @ shift)**2 / (readout @ cov @ readout))


def path_rate(cov: np.ndarray, tangent: np.ndarray = LINK) -> float:
    """Full continuous trajectory FI per time, excluding the initial draw."""
    cov = covariance_matrix(cov)
    return float(np.trace(tangent @ cov @ tangent.T) / 2)


def optimal_bounds(margin: float, production: float) -> tuple[float, float]:
    """Sharp maxima of mean SNR² and path FI over unit force and drift tangent."""
    if margin <= 0 or production < 0:
        raise ValueError("positive margin and nonnegative production required")
    s = production / (2*margin)
    snr = (1 + np.sqrt(s / (1+s))) / margin
    return float(snr), float(snr * (1+s) / 2)


def spectrum(a: np.ndarray, omega: float) -> np.ndarray:
    """Two-sided angular PSD of the stationary vector."""
    transfer = np.linalg.inv(1j * omega * np.eye(2) - a)
    return 2 * transfer @ transfer.conj().T


def information_density(a: np.ndarray, omega: float, tangent: np.ndarray = LINK) -> float:
    """Two-sided FI per unit angular frequency, including the 1/(4 pi) factor."""
    h = tangent @ np.linalg.inv(1j * omega * np.eye(2) - a)
    return float(np.linalg.norm(h + h.conj().T)**2 / (4*pi))


def integrated_rate(a: np.ndarray, tangent: np.ndarray = LINK) -> float:
    """Resolve narrow peaks on the decay scale before integrating the tail."""
    a, poles = stable_drift(a)
    center = max(abs(poles.imag))
    width = min(-poles.real)

    def integral(x, y, scale):
        return quad(lambda t: scale * information_density(a, center + t*scale, tangent),
                    x, y, epsabs=1e-11, epsrel=1e-10)[0]

    # Resolve both poles even for very different real decay times.
    outer = max(center, max(-poles.real))
    total = integral(-min(1, center/width), 1, width)
    scale = width
    while scale < outer:
        if scale < center:
            total += integral(-min(8, center/scale), -1, scale)
        total += integral(1, 8, scale)
        scale *= 8
    return 2 * (total + integral(1, np.inf, scale))


def _transition(b, epsilon, step, g):
    if step <= 0:
        raise ValueError("positive sampling interval required")
    a = sensor(b, epsilon, g)
    cov = covariance(b, epsilon, g)
    dc = covariance_tangent(b, epsilon, g)
    if step * np.linalg.norm(a) < .1:
        # For small steps C - F C Fᵀ cancels. In the block exponential
        # the upper-right block equals the finite noise integral times F⁻ᵀ.
        zero = np.zeros_like(a)
        block = np.block([[a, 2*np.eye(2)], [zero, -a.T]])
        direction = np.block([[LINK, zero], [zero, -LINK.T]])
        value, derivative = expm_frechet(block*step, direction*step)
        f, df = value[:2, :2], derivative[:2, :2]
        noise = value[:2, 2:] @ f.T
        dn = derivative[:2, 2:] @ f.T + value[:2, 2:] @ df.T
        return cov, dc, f, df, noise, dn
    f, df = expm_frechet(a*step, LINK*step)
    noise = cov - f @ cov @ f.T
    cross = df @ cov @ f.T
    derivative = dc - cross - cross.T - f @ dc @ f.T
    return cov, dc, f, df, noise, derivative


def sampled_rate(b: float, epsilon: float, step: float, g: float = 1.) -> float:
    """Exact transition information per time at a finite sampling interval."""
    cov, _, _, df, noise, derivative = _transition(b, epsilon, step, g)
    mean_part = np.trace(np.linalg.solve(noise, df @ cov @ df.T))
    return float((mean_part + snapshot_information(noise, derivative)) / step)


def simulate_scores(b: float, epsilon: float, *, step: float, count: int,
                    seed: int, g: float = 1.) -> tuple[float, float]:
    """Mean squared scores from stationary starts and exact OU transitions."""
    rng = np.random.default_rng(seed)
    cov, dc, f, df, noise, dn = _transition(b, epsilon, step, g)
    x = rng.multivariate_normal(np.zeros(2), cov, size=count)
    y = x @ f.T + rng.multivariate_normal(np.zeros(2), noise, size=count)

    def score(residual, matrix, derivative):
        scaled = residual @ np.linalg.inv(matrix)
        trace = np.trace(np.linalg.solve(matrix, derivative))
        return ((scaled @ derivative * scaled).sum(axis=1) - trace) / 2

    residual = y - x @ f.T
    start = score(x, cov, dc)
    transition = score(residual, noise, dn)
    transition += (residual @ np.linalg.inv(noise) * (x @ df.T)).sum(axis=1)
    return float(np.mean(start**2)), float(np.mean(transition**2) / step)


def experiment() -> dict:
    """Sweep the unfolding link and compare EP and regular geometries."""
    sweep = []
    b = 2.
    for epsilon in [-0.1, -1e-6, 0., 1e-6, 0.1]:
        a, cov = sensor(b, epsilon), covariance(b, epsilon)
        sweep.append({"epsilon": epsilon, "splitting": 2*np.sqrt(abs(b*epsilon)),
                      "entropy": entropy(b, epsilon), "snapshot": link_information(b, epsilon),
                      "path": path_rate(cov), "spectral_integral": integrated_rate(a)})
    e1, e2 = np.eye(2)
    cov = covariance(b, 0)
    model = sensor(b, 0)
    step, count, seed = 0.1, 100000, 512
    start, transition = simulate_scores(b, 0, step=step, count=count, seed=seed)
    peak_snr, peak_rate = optimal_bounds(1, entropy(b, 0))
    return {"b": b, "g": 1, "sweep": sweep,
            "snr2_force_1": mean_snr2(model, cov, e1),
            "snr2_force_2": mean_snr2(model, cov, e2),
            "max_snr2": peak_snr, "max_path_rate": peak_rate,
            "link_path_per_entropy": path_rate(cov) / entropy(b, 0),
            "upper_link_path_per_entropy": path_rate(cov, LINK.T) / entropy(b, 0),
            "rotation_path_per_entropy": path_rate(covariance(1., -1.)) / entropy(1., -1.),
            "step": step, "count": count, "seed": seed,
            "sampled_rate": sampled_rate(b, 0, step), "sampled_rate_mc": transition,
            "snapshot_mc": start}
