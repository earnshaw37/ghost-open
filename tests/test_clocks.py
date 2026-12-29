#!/usr/bin/env python3
"""Independent spectral checks and reproducible telegraph estimates."""

import json
from math import log, pi, sqrt

import numpy as np
import pytest

from ghost_open.clocks import (
    experiment, ring_generator, ring_mode_peak, scalar_psd, simulate_telegraph,
    stationary, telegraph_jacobian, telegraph_targets, three_state_generator,
    three_state_peak,
)


@pytest.fixture(scope="module")
def report():
    return experiment()


def test_target_jacobian_inverse_function_and_zero_curve():
    p, taus = 0.4, (0.25, 3.0)
    a, b = taus
    critical = 1 / sqrt(2 * p * a * b)
    for speed in [1.0, critical, 4.0]:
        jac = telegraph_jacobian(p, speed, taus)
        h = 1e-5
        numerical = np.column_stack([
            (telegraph_targets(p + dp, speed + ds, taus)
             - telegraph_targets(p - dp, speed - ds, taus)) / (2 * h)
            for dp, ds in [(h, 0), (0, h)]
        ])
        np.testing.assert_allclose(jac, numerical, atol=2e-10)
        predicted = p * (1 - p) * (a - b) * (1 - 2 * p * speed**2 * a * b)
        predicted /= ((1 + speed * a) * (1 + speed * b)) ** 2
        assert np.linalg.det(jac) == pytest.approx(predicted, abs=1e-14)
    assert np.linalg.det(telegraph_jacobian(p, 1, (a, a))) == 0
    assert np.linalg.det(telegraph_jacobian(p, 1, taus)) < 0
    assert np.linalg.det(telegraph_jacobian(p, 4, taus)) > 0


def test_telegraph_time_means_and_timescale_sorting(report):
    slow, fast = report["telegraph"]
    for row in [slow, fast]:
        error = np.abs(np.subtract(row["simulated"], row["exact"]))
        assert np.all(error < 5 * np.array(row["standard_errors"]))
        assert max(error) < 0.006
        assert row["simulated"][0] > row["simulated"][1] > row["duty"]**2
        assert row["simulated_difference_det"] == pytest.approx(
            row["exact_difference_det"], abs=0.002
        )
        assert row["simulated_difference_det"] * row["jacobian_det"] > 0
    assert np.all(np.greater(slow["simulated"], fast["simulated"]))


def test_telegraph_longer_window_reduces_ensemble_error():
    taus = (0.25, 3.0)
    truth = telegraph_targets(0.4, 1, taus)

    def rms(duration):
        samples = [simulate_telegraph(0.4, 1, taus, duration, seed) for seed in range(32)]
        return np.sqrt(np.mean((np.array(samples) - truth) ** 2, axis=0))

    assert np.all(rms(2000) < 0.5 * rms(100))


@pytest.mark.parametrize("q", [
    np.zeros(3), np.zeros((3, 2)), np.diag([0, 0, np.inf]),
    three_state_generator([3, 3, 12, 1, 4, 1]).T,
    three_state_generator([-1, 2, 3, 4, 5, 6]),
    np.zeros((3, 3)),  # multiple closed classes
    [[-1, 1, 0], [0, -1, 1], [0, 1, -1]],  # unique law with a transient state
])
def test_invalid_row_generators(q):
    with pytest.raises(ValueError):
        stationary(q)
    with pytest.raises(ValueError):
        scalar_psd(q, [1, 1, -8], 0)
    with pytest.raises(ValueError):
        three_state_peak(q, [1, 1, -8])


def test_three_state_peak_requires_exactly_three_states():
    for q in ([[-1, 1], [1, -1]], ring_generator(4, 1)):
        with pytest.raises(ValueError, match="3, 3"):
            three_state_peak(q)


def test_detailed_balance_nonuniform_laws():
    rng = np.random.default_rng(41)
    for states in (2, 3, 4, 9, 17):
        prob = rng.dirichlet(np.full(states, 2.0))
        conductance = rng.uniform(0.001, 0.05, (states, states))
        q = (conductance + conductance.T) / prob[:, None]
        q -= np.diag(q.sum(axis=1))
        u = rng.normal(size=states)
        np.testing.assert_allclose(stationary(q), prob)
        spectrum = [scalar_psd(q, u, w) for w in np.r_[0, np.logspace(-2, 4, 60)]]
        assert np.all(np.diff(spectrum) < 0)


def test_ring_threshold_including_equality():
    threshold = 4 * log(2 + sqrt(3))
    assert ring_mode_peak(3, 1000)[1] == 0
    assert ring_mode_peak(4, threshold - 1e-8)[1] == 0
    assert ring_mode_peak(4, threshold)[1] == 0
    assert ring_mode_peak(4, threshold + 1e-8)[1] > 0
    assert ring_mode_peak(4, -threshold - 1e-8)[1] > 0
    # At threshold the exact loss is fourth order, with no tie at w>0.
    q = ring_generator(4, threshold)
    u = [1, 0, -1, 0]
    w = 0.1
    ratio = scalar_psd(q, u, w) / scalar_psd(q, u, 0)
    assert 1 - ratio == pytest.approx(w**4 / ((4 / 3)**2 + 4 / 3 * w**2 + w**4))
    for n in (4, 5, 8, 20, 128):
        critical = 2*n*np.arctanh(np.tan(pi/n)/sqrt(3))
        assert ring_mode_peak(n, critical-1e-8)[1] == 0
        assert ring_mode_peak(n, critical+1e-8)[1] > 0


def test_all_ring_harmonics_and_readout_dependence():
    for n in (3, 4, 5, 12):
        for affinity in (0, 3, -12, 35):
            q = ring_generator(n, affinity)
            for k in range(1, n // 2 + 1):
                ratio, peak = ring_mode_peak(n, affinity, k)
                assert ratio <= ring_mode_peak(n, affinity)[0] + 1e-15
                u = np.cos(2 * pi * k * np.arange(n) / n)
                height = scalar_psd(q, u, peak)
                assert height >= scalar_psd(q, u, 0)
                assert (peak > 0) == (ratio > 1 / sqrt(3))
                assert height > scalar_psd(q, u, peak + 0.05)
                if peak > 0:
                    assert height > scalar_psd(q, u, peak * 0.95)
    assert ring_mode_peak(4, 12, 1)[1] > 0
    assert ring_mode_peak(4, 12, 2)[1] == 0


def test_positive_rate_counterexample_with_real_eigenvalues():
    q = three_state_generator([3, 3, 12, 1, 4, 1])
    u = [1, 1, -8]
    np.testing.assert_allclose(stationary(q), np.array([4, 4, 1]) / 9)
    assert np.all(np.isreal(np.linalg.eigvals(q)))
    w, best = three_state_peak(q, u)
    assert best > 1.001
    assert three_state_peak(q) == pytest.approx((w, best))
    for scale in (1e-120, 1e120):
        frequency, ratio = three_state_peak(q * scale, u)
        assert (frequency / scale, ratio) == pytest.approx((w, best))
    for omega in [0, 0.1, 1, w, 3, 4, 100]:
        x = omega**2
        ratio = scalar_psd(q, u, omega) / scalar_psd(q, u, 0)
        assert ratio == pytest.approx((13689 + 351 * x) / (13689 + 342 * x + x*x))
        assert ratio <= best + 1e-14
    assert three_state_peak(q, [1, -1, 0]) == (0, 1)
    with pytest.raises(ValueError):
        three_state_peak(q, [2, 2, 2])


def test_three_state_covariance_undershoot_from_jump_paths():
    q = three_state_generator([3, 3, 12, 1, 4, 1])
    rates = -np.diag(q)
    clockwise = q[np.arange(3), [1, 2, 0]] / rates
    rng = np.random.default_rng(405)
    # For u = 1 - 9 I(state 3), C(t) = 9 P(3 at t | 3 at 0) - 1.
    # Condition on that initial state (index 2) to resolve the small dip.
    n = 300_000
    state = np.full(n, 2)
    next_jump = rng.exponential(1 / rates[2], size=n)
    for lag, sign in ((0.10, 1), (0.34, -1)):
        while (active := np.flatnonzero(next_jump <= lag)).size:
            forward = rng.random(active.size) < clockwise[state[active]]
            state[active] = (state[active] + np.where(forward, 1, -1)) % 3
            next_jump[active] += rng.exponential(1 / rates[state[active]])
        samples = 9 * (state == 2) - 1
        estimate = samples.mean()
        se = samples.std(ddof=1) / sqrt(n)
        exact = sum(
            (4 + s * 8 / sqrt(3)) * np.exp(-(12 + s * 3 * sqrt(3)) * lag)
            for s in (-1, 1)
        )
        assert abs(estimate - exact) < 5 * se
        assert sign * estimate > 4 * se


def test_three_state_boundary_and_fixed_affinity_bound():
    # Exit rates (16, 16, 136) give M/m=6. At rho=1/4 the PSD is flat to order two.
    for rho in (0.24, 0.25, 0.26):
        f, r = 8 * (1 + rho), 8 * (1 - rho)
        q = three_state_generator([f, f, 8.5*f, r, 8.5*r, r])
        w, ratio = three_state_peak(q)
        assert (ratio > 1) == (rho > 0.25)
        if rho == 0.25:
            assert w == pytest.approx(0, abs=1e-5)
    for rho in (0.03, 0.5, 0.99):
        b = 100_000
        f, r = 1 + rho, 1 - rho
        q = three_state_generator([f, f, b*f, r, b*r, r])
        _, ratio = three_state_peak(q, [1, 1, 0])
        assert 0 < 1 + rho**2 / 3 - ratio < 2e-5


def test_three_state_optimization_against_eigenvectors_and_resolvents():
    rng = np.random.default_rng(404)
    for _ in range(80):
        rates = 10 ** rng.uniform(-2, 2, 6)
        q = three_state_generator(rates)
        root = np.sqrt(stationary(q))
        h = -q * root[:, None] / root[None, :]
        sym = (h + h.T) / 2
        skew = (h - h.T) / 2
        (_, slow, fast), vectors = np.linalg.eigh(sym)
        a2 = np.sum(skew**2) / 2
        k = a2 / (slow * fast)
        assert k < 1 / 3
        affinity = log(np.prod(rates[:3]) / np.prod(rates[3:]))
        assert k <= np.tanh(affinity / 6)**2 / 3 + 1e-12
        w, best = three_state_peak(q)
        assert (w > 0) == ((fast + 2 * slow) * a2 > slow**3)
        assert best <= 1 + k + 1e-12
        best_u = vectors[:, -1] / root
        np.testing.assert_allclose(three_state_peak(q, best_u), (w, best), rtol=1e-8)
        for u in (best_u, rng.normal(size=3)):
            freq, height = three_state_peak(q, u)
            at_zero = scalar_psd(q, u, 0)
            assert scalar_psd(q, u, freq) / at_zero == pytest.approx(height, abs=2e-10)
            assert scalar_psd(q, u, freq + slow) / at_zero <= height + 2e-10
            assert height <= best + 1e-10


def test_random_and_adversarial_search_and_sharpness(report):
    json.dumps(report, allow_nan=False)
    search = report["three_state_search"]
    assert 0 < search["random_readout_peaks"] < search["optimized_readout_peaks"]
    assert 1 < search["random_readout_max"] <= search["optimized_readout_max"] < 4 / 3
    assert 1.25 < search["joint_search_ratio"] < 4 / 3
    assert search["joint_search_ratio"] == pytest.approx(
        search["joint_search_resolvent_ratio"], abs=1e-9
    )
    ratios = [row["peak_ratio"] for row in report["approach_to_bound"]]
    assert all(np.diff(ratios) > 0)
    assert 0 < 4 / 3 - ratios[-1] < 3e-5
