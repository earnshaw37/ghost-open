#!/usr/bin/env python3
"""Cross-check information budgets, discrete optima and sampled feedback."""

from math import exp, expm1, log, log1p

import numpy as np
import pytest

from ghost_open import coarse as c


def test_precision_by_full_gaussian_conditioning():
    rng = np.random.default_rng(204)
    for _ in range(60):
        k = int(rng.integers(1, 25))
        p, v, rate = 10 ** rng.uniform(-1, 1, 3)
        empirical_cov = p * np.ones((k, k)) + v * np.eye(k)
        for n, fn in [(k, c.distributed), (1, c.pooled)]:
            transform = np.eye(k) if n == k else np.ones((1, k)) / k
            raw = transform @ empirical_cov @ transform.T
            noise = np.diag(raw) / expm1(c.LOG4 * rate / n)
            cross = transform @ np.full(k, p)
            posterior = p - cross @ np.linalg.solve(raw + np.diag(noise), cross)
            assert fn(k, rate, p/v) == pytest.approx(p/posterior, rel=1e-11)


def test_integer_optimum_and_tail_over_random_rates():
    rng = np.random.default_rng(211)
    for _ in range(120):
        r = 1 + 10 ** rng.uniform(-1, 1.7)
        rate = rng.uniform(0.01, 12)
        best = c.optimal_count(rate, r)
        assert 1 <= best < 500
        values = [c.distributed(k, rate, r) for k in range(1, 501)]
        assert np.argmax(values) + 1 == best
        assert np.all(np.diff(values[best-1:]) < 0)
        assert np.all(np.diff(values[:best]) > 0)
    assert c.optimal_count(4, 1.00001) > 300000
    assert c.optimal_count(4, 1.0001) == 36970


@pytest.mark.parametrize("r", [0.1, 1.0, 1.01, 2, 16, 64])
def test_rate_conventions_and_limits(r):
    rate = 4.0
    cap = 4**rate
    last = 0
    for k in [1, 2, 3, 8, 64, 1000, 10**8]:
        dist = c.distributed(k, rate, r)
        joint = c.joint_budget(k, rate, r)
        pool = c.pooled(k, rate, r)
        assert joint > last
        assert log(joint) - k * log1p(-(joint - 1)/(k*r)) == pytest.approx(c.LOG4 * rate)
        if k == 1:
            assert dist == pytest.approx(pool)
            assert joint == pytest.approx(pool)
        else:
            assert dist < joint < pool
        last = joint
    assert dist == pytest.approx(1 + c.LOG4 * rate * r / (1 + r))
    assert log(joint) + (joint - 1)/r == pytest.approx(c.LOG4 * rate)
    assert pool == pytest.approx(cap, rel=3e-5)
    if r <= 1:
        assert c.optimal_count(rate, r) is None
        assert np.all(np.diff([c.distributed(i, rate, r) for i in range(1, 200)]) > 0)
    if r == 16:
        assert c.distributed(1, rate, r) == pytest.approx(c.distributed(2, rate, r))
        assert c.optimal_count(rate, r) == 1


@pytest.mark.parametrize("fn", [c.distributed, c.pooled, c.joint_budget])
def test_budget_endpoints(fn):
    assert fn(8, 0, 10) == 1
    assert fn(8, 3, 0) == 1
    assert fn(8, 1000, 10) == pytest.approx(81)
    with pytest.raises(ValueError):
        fn(0, 3, 2)


@pytest.mark.parametrize("kind", ["distributed", "pooled"])
def test_strict_stability_boundary_and_ensemble(kind):
    k, g = 8, 2.0
    boundary = c.threshold(k, g, kind)
    at, _ = c.feedback(k, boundary, g, kind, 500)
    below, _ = c.feedback(k, boundary-0.1, g, kind, 250)
    above, _ = c.feedback(k, boundary+0.1, g, kind, 500)
    assert np.all(np.diff(at) >= 1 - 1e-10)
    assert 1 < at[-1]/at[250] < 2.05
    assert below[-1] > 1e6
    assert above[-1] == pytest.approx(above[-2], rel=1e-9)
    pred, observed = c.feedback(k, 1.25, g, kind, 32, samples=30000)
    np.testing.assert_allclose(observed, pred, rtol=0.04)
    assert pred[-1] > 1e5 if kind == "distributed" else pred[-1] < 5


def test_sampled_mode_and_continuous_limit():
    from scipy.linalg import expm
    n, a, b = 9, 0.3, 2
    proj = np.ones((n, n)) / n
    transverse = np.eye(n) - proj
    for h in (1.0, 0.001, 1e-6):
        g = exp(a*h)
        np.testing.assert_allclose(expm((a*proj-b*transverse)*h),
                                   g*proj+exp(-b*h)*transverse, atol=1e-14)
        assert c.threshold(1, g, "distributed") == pytest.approx(c.threshold(n, g, "pooled"))
        assert c.threshold(n, g, "distributed") > c.threshold(n, g, "pooled")
    assert c.threshold(n, g, "distributed")/h == pytest.approx(a/log(2))


def test_very_high_rate_pooled_feedback():
    pred, observed = c.feedback(8, 1000, 2, "pooled", steps=1, samples=10000)
    assert pred[-1] == pytest.approx(1 + 4/9)
    assert observed[-1] == pytest.approx(pred[-1], rel=.04)
