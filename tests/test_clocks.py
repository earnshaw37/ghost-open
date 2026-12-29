#!/usr/bin/env python3
"""Independent spectral checks and reproducible telegraph estimates."""

from fractions import Fraction
from itertools import permutations
import json
from math import log, pi, sqrt

import numpy as np
import pytest

from ghost_open.clocks import (
    _four_operators, _readout_operators, bipolar_peak, cycle_generator, erlang_ratio,
    experiment, fast_slow_limit, five_cycle_powers, ring_generator, ring_mode_peak, scalar_psd,
    simulate_telegraph,
    stationary, telegraph_jacobian, telegraph_targets, three_state_generator,
    three_state_peak, uniform_ring_supremum,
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


def test_uniform_and_erlang_peaks(report):
    bounds = report["four_state_comparison"]
    uniform = report["spectral_examples"]["uniform"]
    assert uniform["ratio"] == pytest.approx((1 + sqrt(2)) / 2)
    assert uniform["frequency"]**2 == pytest.approx(2 * (sqrt(2) - 1))
    assert bounds["uniform_supremum"] == pytest.approx(uniform["ratio"])
    optimum = bounds["erlang_optimal_fast"]
    x_star = bounds["erlang_optimal_frequency"]**2
    assert erlang_ratio(optimum, x_star) == pytest.approx(bounds["erlang_max"])
    assert erlang_ratio(100, 36) > 1.502
    assert erlang_ratio(1e6, 1e6) == pytest.approx(1.5, abs=2e-6)
    for b in (1, 10, 50, optimum, 1000):
        q = cycle_generator([b, 1, 1, 1])
        assert np.count_nonzero(np.iscomplex(np.linalg.eigvals(q))) == 2
        u = [1, 0, 0, 0]
        dc = scalar_psd(q, u, 0)
        for x in [0, 1, b, x_star, 5e4]:
            ratio = scalar_psd(q, u, sqrt(x)) / dc
            assert ratio == pytest.approx(erlang_ratio(b, x), abs=1e-9)
            assert ratio <= (9*x*x + 28*x + 36) / (6*(x*x + 3*x + 6)) + 1e-10


@pytest.mark.parametrize("affinity", [-np.inf, -12, 0, 1, 4, np.inf])
def test_bipolar_odd_block_peak_and_full_spectrum(affinity):
    u = [1, 0, -1, 0]
    eta = np.tanh(affinity / 8)
    for k in (1, 5, 6, 100):
        for chord in (0, 0.1):
            q = cycle_generator([k, 1, k, 1], affinity)
            q += chord * (np.roll(np.eye(4), 2, axis=1) - np.eye(4))
            np.testing.assert_allclose(stationary(q), np.array([1, k, 1, k]) / (2*k + 2))
            delta = (k-1)**2 - 4*k*eta**2
            roots = np.roots([1, -(k+1+4*chord), (k+2*chord)*(1+2*chord)+k*eta**2])
            rates = np.linalg.eigvals(-q)
            for expected in [0, k+1, *roots]:
                assert min(abs(rates - expected)) < 1e-9
            if delta != 0:
                assert np.all(np.isreal(rates)) == (delta > 0)
            w, best = bipolar_peak(k, 1, affinity, chord)
            dc = scalar_psd(q, u, 0)
            assert scalar_psd(q, u, w) / dc == pytest.approx(best, abs=2e-10)
            assert best <= 1 + eta**2 + 1e-12
            for trial in [0, w / 2, 1.25*w, k]:
                assert scalar_psd(q, u, trial) / dc <= best + 2e-10
            if not chord:
                assert (w > 0) == (eta**2 * k * (k+2) > 1)
                at_p = scalar_psd(q, u, sqrt(k * (1 + eta**2))) / dc
                assert at_p == pytest.approx(k * (1 + eta**2) / (k+1))
    if affinity != 0:
        w, best = bipolar_peak(1e5, 1, affinity, 1e-5)
        assert 0 < 1 + eta**2 - best < 5e-5
        for scale in (1e-100, 1e100):
            peak, ratio = bipolar_peak(1e5 * scale, scale, affinity, 1e-5 * scale)
            assert (peak / scale, ratio) == pytest.approx((w, best))


def test_five_real_poles_and_exact_rational_violation(report):
    case = report["spectral_examples"]["five"]
    exits = case["exits"]
    u = case["readout"]
    q = cycle_generator(exits)
    assert np.all(np.isreal(np.linalg.eigvals(q)))
    # Clear the denominators in the characteristic equation.
    def polynomial(x):
        return (1-x)**2 * (100-x)**2 * (200-x) - 100**2 * 200

    assert polynomial(0) == 0
    assert [polynomial(x) > 0 for x in (1, 50, 100, 150, 200)] == [
        False, True, False, True, False,
    ]
    # Exact solution of (10i I - Q)h = u with a common integer denominator.
    den = 42548300801
    re = [-3318691001, -254025001000, 1650948699, 336838739800, 167920982800]
    im = [29325461080, -3861448930, -29263949030, -12754462040, 20929411940]
    for i, k in enumerate(exits):
        j = (i + 1) % len(exits)
        assert k*(re[i] - re[j]) - 10*im[i] == den*u[i]
        assert k*(im[i] - im[j]) + 10*re[i] == 0
    f = [Fraction(g, k) for g, k in zip(u, exits)]
    assert sum(f) == 0
    ratio = 2 * sum(a*b for a, b in zip(f, re)) / (den * sum(a*a for a in f))
    assert ratio == Fraction(3544856638702, 1489190528035) > Fraction(119, 50)
    assert case["ratio"] == pytest.approx(float(ratio))
    assert case["frequency"] == 10


def test_five_cycle_strengthened_bound_and_resolvent(report):
    rng = np.random.default_rng(4055)
    for _ in range(100):
        k = 10**rng.uniform(-2, 2, 5)
        omega = 10**rng.uniform(-1, 1)
        f = rng.normal(size=5)
        f -= f.mean()
        dc, dx, dy = five_cycle_powers(k, f, omega)
        assert dy > 0 and 12*dc > 5*dx + 6*dy
        q, flux = cycle_generator(k), 1/np.sum(1/k)
        assert scalar_psd(q, k*f, 0)/flux == pytest.approx(dc, rel=1e-9)
        assert scalar_psd(q, k*f, omega)/flux == pytest.approx(dx+dy, rel=1e-9)
        # Imaginary part gives d_i = omega*x_i/k_i.
        h = np.linalg.solve(1j*omega*np.eye(5) - q, k*f)
        assert np.sum((omega*h.real/k)**2) == pytest.approx(dy, rel=1e-9)
    five = report["five_cycle"]
    assert five["supremum"] == 12/5
    rows = five["approach"]
    assert all(row["strengthened_gap_per_flux"] > 0 for row in rows)
    assert all(a["ratio"] < b["ratio"] for a, b in zip(rows, rows[1:]))
    assert 0 < 12/5 - rows[-1]["ratio"] < 3e-6
    for k, f, w in (([1]*4, [1, -1, 0, 0, 0], 1), ([1]*5, [0]*5, 1),
                    ([1]*5, [1]*5, 1), ([1]*5, [1, -1, 0, 0, 0], 0)):
        with pytest.raises(ValueError):
            five_cycle_powers(k, f, w)


def test_five_state_scan_and_local_search(report):
    scan = report["five_state_scan"]
    assert scan["per_ensemble"] == 12_000
    assert 1 < scan["dense_max"] < scan["sparse_max"] < 12/5
    search = report["five_state_local_search"]
    assert len(search["best_per_start"]) == search["starts"] == 3
    assert 2.39998 < search["ratio"] < 12/5
    q = np.array(search["generator"])
    off_cycle = ~(np.eye(5, dtype=bool) | np.roll(np.eye(5, dtype=bool), 1, axis=1))
    assert np.count_nonzero(q > 0) == 20
    assert 0 < q[off_cycle].max() == search["max_off_cycle_rate"] < 1e-4
    assert search["resolvent_ratio"] == pytest.approx(search["ratio"], abs=2e-8)


def test_four_state_readout_optimizer_and_affinity_sector():
    rng = np.random.default_rng(4040)
    forms, maps, generators = _four_operators(rng.uniform(-2, 2, (80, 12)))
    for form, transform, q in zip(forms, maps, generators):
        # Independently enumerate all cycles and whiten the flux form.
        affinity = max(
            sum(log(q[i, j] / q[j, i]) for i, j in zip(c, c[1:] + c[:1]))
            for n in (3, 4) for c in permutations(range(4), n)
        )
        flux = (-stationary(q)[:, None] * q)[:3, :3]
        root = np.linalg.cholesky((flux + flux.T) / 2)
        inv = np.linalg.inv(root)
        sector = np.linalg.norm(inv @ flux @ inv.T, 2)**2
        assert sector <= 1 + np.tanh(affinity / 8)**2 + 1e-10
        values, vectors = np.linalg.eigh(form)
        assert values[-1] <= sector + 1e-10
        for ratio, v in zip(values, vectors.T):
            u = -q[:, :3] @ transform @ v
            assert scalar_psd(q, u, 1) / scalar_psd(q, u, 0) == pytest.approx(
                ratio, abs=2e-9
            )


def test_all_twelve_rates_adversarial_search(report):
    search = report["four_state_search"]
    assert len(search["best_per_start"]) == search["starts"] >= 2
    assert search["ratio"] == max(search["best_per_start"])
    assert 1.95 < search["ratio"] < 2
    assert search["ratio"] == pytest.approx(search["resolvent_ratio"], abs=1e-8)
    q = np.array(search["generator"])
    assert np.all(q[~np.eye(4, dtype=bool)] > 0)
    assert report["bipolar_approach"][-1]["peak_ratio"] > 1.9999


def test_invalid_cycle_inputs():
    for exits in ([1, 1], [1, 0, 1], [1, np.inf, 2], [[1, 2, 3]]):
        with pytest.raises(ValueError):
            cycle_generator(exits)
    with pytest.raises(ValueError):
        bipolar_peak(1, 2)
    with pytest.raises(ValueError):
        bipolar_peak(2, chord=-1)
    with pytest.raises(ValueError):
        erlang_ratio(1, -1)


def test_cycle_limits_with_extreme_time_scale_separation():
    # The peak remains representable even when the squared exit ratio is not.
    w, ratio = bipolar_peak(1e200, 1e-200)
    assert w == pytest.approx(2**0.25)
    assert ratio == pytest.approx(2)
    assert erlang_ratio(1e200, 1e200) == pytest.approx(1.5)
    assert bipolar_peak(1, 1, chord=1e200) == (0, 1)


def test_fast_slow_quotient_over_all_block_sizes():
    # Every partition with p slow barriers is a composition into p parts m_j+1.
    for m in range(2, 12):
        center = np.eye(m) - 1/m
        best = 0
        for mask in range(1 << (m-1)):
            starts = [0] + [i for i in range(1, m) if mask & (1 << (i-1))]
            form = np.zeros((m, m))
            for a, b in zip(starts, starts[1:] + [m]):
                form[a+1:b, a+1:b] = np.eye(b-a-1) + 1
            best = max(best, np.linalg.eigvalsh(center @ form @ center)[-1])
        assert best == pytest.approx(fast_slow_limit(m))
    for n in (1, 2.5):
        with pytest.raises(ValueError):
            fast_slow_limit(n)
    with pytest.raises(ValueError):
        uniform_ring_supremum(2)


def test_uniform_crossover_and_hierarchy(report):
    rows = report["hierarchy"]
    assert [row["states"] for row in rows] == list(range(2, 15))
    assert rows[0]["uniform"] is None
    assert uniform_ring_supremum(4) == pytest.approx((1+sqrt(2))/2)
    assert uniform_ring_supremum(5) == pytest.approx((1+sqrt(5))/2)
    for row in rows[1:]:
        m = row["states"]
        q = ring_generator(m, np.inf)
        u = np.cos(2*pi*np.arange(m)/m)
        w = ring_mode_peak(m, np.inf)[1]
        assert row["uniform"] == pytest.approx(scalar_psd(q, u, w)/scalar_psd(q, u, 0))
        assert (row["uniform"] > row["fast_slow"]) == (m >= 10)
        assert max(row["uniform"], row["fast_slow"]) <= row["sector_bound"] + 1e-13
    assert uniform_ring_supremum(10**7)/10**14 == pytest.approx(1/(2*pi*pi), rel=1e-12)


def test_twenty_rate_search_and_independent_maximization(report):
    search = report["five_state_search"]
    assert len(search["best_per_start"]) == search["starts"] >= 2
    assert search["ratio"] == max(search["best_per_start"])
    assert 2.399 < search["ratio"] < fast_slow_limit(5)
    assert search["ratio"] == pytest.approx(search["resolvent_ratio"], abs=2e-7)
    assert np.count_nonzero(np.array(search["generator"]) > 0) == 20
    rng = np.random.default_rng(551)
    forms, maps, chains = _readout_operators(rng.uniform(-2, 2, (16, 20)), 5)
    for form, transform, q in zip(forms, maps, chains):
        values, vectors = np.linalg.eigh(form)
        for value, v in zip(values, vectors.T):
            u = -q[:, :-1] @ transform @ v
            assert scalar_psd(q, u, 1)/scalar_psd(q, u, 0) == pytest.approx(value, abs=1e-9)


def test_six_state_breach_with_and_without_complex_poles(report):
    case = report["six_state_breach"]
    a, b, c, _, _, d = case["exits"]
    w, u = case["frequency"], np.array(case["readout"])
    for shortcut, key, exact in (
        (case["shortcut_5_to_1"], "ratio", Fraction(534724499, 178198660)),
        (0, "one_way_ratio", Fraction(3163954811924, 1054094808425)),
    ):
        q = cycle_generator(case["exits"])
        q[4, 5] -= shortcut
        q[4, 0] = shortcut
        weights = np.array([1/a, 1/b, 1/c, 1/b, 1/a, (1-shortcut/a)/d])
        np.testing.assert_allclose(stationary(q), weights/weights.sum())
        np.testing.assert_allclose(-q @ [0, -1, -2, -2, -1, 0], u)
        assert np.count_nonzero(np.iscomplex(np.linalg.eigvals(q))) == (4 if shortcut else 0)
        assert exact > fast_slow_limit(6)
        assert case[key] == pytest.approx(float(exact), abs=1e-12)
        # Directly solve without the stationary lift at positive frequency.
        h = np.linalg.solve(1j*w*np.eye(6)-q, u)
        assert (weights*u) @ h.real / 2 == pytest.approx(float(exact), abs=1e-12)
        if shortcut:
            f = u // np.array(case["exits"])
            v = u
            moments = []
            for _ in range(9):
                moments.append(f @ v % 19)
                v = q.astype(int) @ v % 19
            assert moments == [5, 16, 14, 10, 11, 12, 17, 5, 5]
            hankel = np.lib.stride_tricks.sliding_window_view(moments, 5)
            assert round(np.linalg.det(hankel)) % 19 == 1
