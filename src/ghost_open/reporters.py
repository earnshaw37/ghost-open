#!/usr/bin/env python3
"""[Numerical / Stochastic Observation] Experiments for investigation 3.

Spectra use Cov(X(t+u), X(t)) and the Fourier kernel exp(-i omega u).
OU matrices are drift A, noise covariance per unit time Q and stationary K.
"""

import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov

from ._validation import covariance_matrix, generator_matrix, real_array, stable_drift


def stationary_ou(a, q):
    """Stationary covariance for a stable real drift and PSD noise."""
    a, _ = stable_drift(a)
    q = covariance_matrix(q, shape=a.shape, semidefinite=True)
    k = solve_continuous_lyapunov(a, -q)
    return (k + k.T) / 2


def reporter_ou(rate, rho, tau):
    """Lift equilibrium OU readings to (z1,z2,v1,v2), v = dz/dt."""
    tau = np.asarray(tau, dtype=float)
    if tau.shape != (2,) or np.any(tau <= 0) or rate <= 0 or abs(rho) >= 1:
        raise ValueError("Require two positive times, positive rate and |rho| < 1")
    p = np.diag(1 / tau)
    eye = np.eye(2)
    a = np.block([[np.zeros((2, 2)), eye], [-rate * p, -rate * eye - p]])
    q = np.zeros((4, 4))
    q[2:, 2:] = 2 * rate * p @ np.array([[1, rho], [rho, 1]]) @ p
    return a, q, stationary_ou(a, q)


def reversed_drift(a, k, parity):
    """Stationary reverse by Gaussian regression with coordinate parities."""
    r = np.diag(parity)
    return r @ np.linalg.solve(k, a @ k).T @ r


def path_kl(a, q, k, parity):
    """Return the intercept and rate in nats for the OU models in the note.

    Accept full-rank noise or the kinetic block form with noiseless dz = v dt.
    """
    r = np.diag(parity)
    delta = a - reversed_drift(a, k, parity)
    active = np.diag(q) > 0
    if not np.allclose(r @ q @ r, q) or not np.allclose(delta[~active], 0):
        raise ValueError("Incompatible reversal on diffusion or noiseless rows")
    residual = delta[active] @ k @ delta[active].T
    kl0 = np.trace(np.linalg.solve(r @ k @ r, k) - np.eye(len(k))) / 2
    rate = np.trace(np.linalg.solve(q[np.ix_(active, active)], residual)) / 2
    return float(kl0), float(rate)


def ou_spectrum(a, q, omega):
    response = np.linalg.solve(1j * omega * np.eye(len(a)) - a, np.eye(len(a)))
    return response @ q @ response.conj().T


def markov_spectrum(generator, pi, omega):
    """Centered state indicators for a column generator and stationary law pi."""
    generator = generator_matrix(generator, column=True)
    pi = real_array(pi, "stationary law pi for a column generator")
    if (pi.shape != (len(generator),) or np.any(pi < 0)
            or not np.isclose(pi.sum(), 1, rtol=1e-10, atol=0)):
        raise ValueError("column generator requires a normalized nonnegative vector pi")
    if np.any(abs(generator @ pi) > 1e-10 * (abs(generator) @ pi)):
        raise ValueError("pi must be stationary for the column generator (generator @ pi = 0)")
    cov = np.diag(pi) - np.outer(pi, pi)
    # Shift only the stationary eigenvalue, which also handles zero frequency.
    damped = generator - pi[:, None]
    half = np.linalg.solve(1j * omega * np.eye(len(pi)) - damped, cov)
    return half + half.conj().T


def ring_spectrum(forward, backward, omega):
    eye = np.eye(3)
    generator = (forward * np.roll(eye, 1, axis=0)
                 + backward * np.roll(eye, -1, axis=0)
                 - (forward + backward) * eye)
    return markov_spectrum(generator, np.full(3, 1 / 3), omega)


def observed(spectrum, response, noise=None):
    """Independent additive noise powers at the same frequency."""
    h = np.asarray(response)
    result = np.outer(h, h.conj()) * spectrum
    if noise is not None:
        result += np.diag(noise)
    return result


def triad(s, indices=(0, 1, 2)):
    i, j, k = indices
    return s[i, j] * s[j, k] * s[k, i]


def _precision_gap(cov, backward_cov):
    # The permutations and sign flips used here preserve the determinant.
    eye = np.eye(len(cov))
    return np.linalg.solve(backward_cov, eye) - np.linalg.solve(cov, eye)


def _quadratic(samples, matrix):
    return np.einsum("ni,ij,nj->n", samples, matrix, samples) / 2


def _mean_se(independent):
    return (float(independent.mean()),
            float(independent.std(ddof=1) / np.sqrt(len(independent))))


def trajectories(seed=314159, paths=8192, steps=32, dt=0.125):
    """Exact stationary Gaussian transitions. One independent score per path."""
    if steps < 4 or paths < 2 or dt <= 0:
        raise ValueError("Need >=4 steps, >=2 paths and a positive time step")
    lam, rho, tau = 1.0, 0.75, (0.5, 2.0)
    a, q, k = reporter_ou(lam, rho, tau)
    b1, b2 = (1 / (1 + lam * time) for time in tau)
    omega = rho * (b1 - b2) / sum(tau)
    parity = (1, 1, -1, -1)
    kl0, rate = path_kl(a, q, k, parity)
    f = expm(a * dt)
    chol = np.linalg.cholesky(k - f @ k @ f.T)
    joint = np.block([[k, k @ f.T], [f @ k, k]])
    swap = np.roll(np.eye(8), 4, axis=0) * np.tile(parity, 2)
    gap = _precision_gap(joint, swap @ joint @ swap.T)
    r = np.diag(parity)
    gap0 = _precision_gap(k, r @ k @ r)
    step_rate = (np.trace(gap @ joint) / 2 - kl0) / dt

    # A separate witness uses only the two z readings at times 0 and 4 dt.
    lagged = (expm(a * (4 * dt)) @ k)[:2, :2]
    zcov = k[:2, :2]
    pair = np.block([[zcov, lagged.T], [lagged, zcov]])
    perm = [2, 3, 0, 1]
    z_gap = _precision_gap(pair, pair[np.ix_(perm, perm)])

    rng = np.random.default_rng(seed)
    y = rng.standard_normal((paths, 4)) @ np.linalg.cholesky(k).T
    z0 = y[:, :2].copy()
    curl = np.zeros(paths)
    log_ratio = np.zeros(paths)
    for step in range(1, steps + 1):
        nxt = y @ f.T + rng.standard_normal(y.shape) @ chol.T
        curl += (y[:, 0] * y[:, 3] - y[:, 1] * y[:, 2]) / 2
        # Joint log ratio minus the marginal log ratio is a kernel log ratio.
        log_ratio += _quadratic(np.column_stack((y, nxt)), gap) - _quadratic(y, gap0)
        if step == 4:
            pair_scores = _quadratic(np.column_stack((z0, nxt[:, :2])), z_gap)
        y = nxt

    omega_mc, omega_se = _mean_se(curl / steps)
    pair_mc, pair_se = _mean_se(pair_scores)
    rate_mc, rate_se = _mean_se(log_ratio / (steps * dt))
    return {
        "seed": seed, "paths": paths, "steps": steps, "dt": dt,
        "omega": omega, "omega_mc": omega_mc, "omega_se": omega_se,
        "z_pair_kl": float(np.trace(z_gap @ pair) / 2),
        "z_pair_kl_mc": pair_mc, "z_pair_kl_se": pair_se,
        "grid_rate": float(step_rate), "grid_rate_mc": rate_mc, "grid_rate_se": rate_se,
        "path_kl_intercept": kl0, "path_kl_rate": rate,
    }


def experiment():
    """Fixed-seed stochastic witness and deterministic three-channel controls."""
    results = trajectories()
    cycle = ring_spectrum(3, 1, 3)
    h = 1 / (1 + 3j * np.array([0.25, 0.5, 1.0]))
    results["ring_imag"] = float(triad(cycle).imag)
    results["ring_filtered_imag"] = float(triad(observed(cycle, h, [3, 1, 4])).imag)
    results["ring_entropy_rate"] = float(2 * np.log(3))
    a = -np.diag([1.0, 2.0, 4.0])
    for name, edge in (("bridge", 0), ("complete", 1)):
        q = np.array([[3, 1, edge], [1, 3, 1], [edge, 1, 3]], dtype=float)
        s = ou_spectrum(a, q, 3)
        results[name + "_imag"] = float(triad(s).imag)
        results[name + "_entropy_rate"] = path_kl(a, q, stationary_ou(a, q), [1] * 3)[1]
    return results
