#!/usr/bin/env python3
"""Independent Lyapunov, spectral, score and extremal checks for note 05."""

from math import pi

import numpy as np
import pytest
from scipy.linalg import solve_continuous_lyapunov

from ghost_open import ep

I = np.eye(2)


def lyapunov(a):
    return solve_continuous_lyapunov(a, -2*I)


def production(a, cov):
    j = a + np.linalg.inv(cov)
    return np.trace(j @ cov @ j.T)


def test_exact_covariance_current_and_snapshot_fisher():
    rng = np.random.default_rng(551)
    for _ in range(120):
        g = rng.uniform(.4, 3)
        b = rng.uniform(-6, 6)
        e = rng.uniform(-2, 2)
        if e*b >= g*g*.95:
            e *= -1
        a = ep.sensor(b, e, g)
        c = ep.covariance(b, e, g)
        dc = ep.covariance_tangent(b, e, g)
        expected = lyapunov(a)
        np.testing.assert_allclose(c, expected, atol=1e-12)
        np.testing.assert_allclose(a @ dc + dc @ a.T, -ep.LINK @ c - c @ ep.LINK.T,
                                   atol=2e-10)
        assert production(a, expected) == pytest.approx(ep.entropy(b, e, g))
        assert ep.snapshot_information(c, dc) == pytest.approx(ep.link_information(b, e, g))


@pytest.mark.parametrize("epsilon", [-1., -1e-8, 0., 1e-8, .25, .48])
def test_splitting_spectral_density_and_path_limit(epsilon):
    a = ep.sensor(2, epsilon)
    eig = np.linalg.eigvals(a)
    assert abs(eig[0]-eig[1]) == pytest.approx(2*np.sqrt(abs(2*epsilon)))
    for tangent in (ep.LINK, np.array([[1., .25], [-.5, 1.]])):
        rate = ep.path_rate(lyapunov(a), tangent)
        assert ep.integrated_rate(a, tangent) == pytest.approx(rate, rel=1e-9)
        for omega in (0, .7, 3, 30):
            h = 1e-6
            ds = (ep.spectrum(a+h*tangent, omega) - ep.spectrum(a-h*tangent, omega))/(2*h)
            scaled = np.linalg.solve(ep.spectrum(a, omega), ds)
            value = np.trace(scaled @ scaled).real / (4*pi)
            assert ep.information_density(a, omega, tangent) == pytest.approx(
                value, rel=2e-6, abs=1e-11)
    assert ep.sampled_rate(2, epsilon, .0001) == pytest.approx(
        ep.path_rate(lyapunov(a)), rel=1e-4)


def test_defective_limit_is_regular_and_instability_is_excluded():
    assert ep.link_information(2, 0) == pytest.approx(1.75)
    assert ep.path_rate(ep.covariance(2, 0)) == pytest.approx(1.5)
    for sign in [-1, 1]:
        assert ep.link_information(2, sign*1e-9) == pytest.approx(1.75, abs=1e-7)
    with pytest.raises(ValueError):
        ep.covariance(2, .5)
    assert ep.link_information(2, .499999) > 1e10


@pytest.mark.parametrize("a", [I, ep.LINK - ep.LINK.T, np.diag([-1, 0]),
                               np.diag([-1, np.inf]), np.ones((2, 3))])
def test_stationary_quantities_require_strictly_stable_drift(a):
    with pytest.raises(ValueError):
        ep.mean_snr2(a, I, I[0])
    with pytest.raises(ValueError):
        ep.integrated_rate(a)


@pytest.mark.parametrize("cov", [
    np.ones((2, 2)), [[1, 3], [3, 9]], [[1, 2], [2, 1]], [[1, 1], [0, 1]],
    np.diag([1, np.nan]), np.eye(3),
])
def test_information_requires_matching_positive_definite_covariance(cov):
    for readout in (None, I[0]):
        with pytest.raises(ValueError):
            ep.mean_snr2(-I, cov, I[0], readout)
    with pytest.raises(ValueError):
        ep.path_rate(cov)
    with pytest.raises(ValueError):
        ep.snapshot_information(cov, I)


def test_forcing_and_drift_perturbations_are_distinct():
    b = 2
    a, c = ep.sensor(b, 0), ep.covariance(b, 0)
    e1, e2 = I
    assert ep.mean_snr2(a, c, e1) == pytest.approx(.5)
    assert ep.mean_snr2(a, c, e2) == pytest.approx(1.5)
    assert ep.mean_snr2(a, c, e2, e1) == pytest.approx(4/3)
    # Both tangents split the eigenvalues at order sqrt(epsilon).
    assert ep.path_rate(c, ep.LINK) > .5
    losing = np.outer(e2, [1, -3])/np.sqrt(10)
    assert ep.path_rate(c, losing) < .5
    assert ep.path_rate(c, ep.LINK.T) == .5
    for drift in (a, ep.sensor(1, -1), -I):
        h = np.linalg.inv(-drift)
        np.testing.assert_allclose(h.T @ np.linalg.solve(ep.spectrum(drift, 0), h),
                                   .5*I, atol=1e-12)


@pytest.mark.parametrize("b", [.1, .5, 1., 4., 15.])
def test_cost_matched_rotation_and_reciprocal_reference(b):
    a, c = ep.sensor(b, 0), ep.covariance(b, 0)
    rot = ep.sensor(b/2, -b/2)
    sigma = production(a, c)
    assert production(rot, I) == pytest.approx(sigma)
    assert ep.link_information(b/2, -b/2) == pytest.approx(1/(4+b*b))
    assert ep.entropy(0, 0) == 0
    assert ep.link_information(0, 0) == .25
    assert (ep.path_rate(c) - ep.path_rate(I))/sigma == pytest.approx(.5)
    snr, rate = ep.optimal_bounds(1, sigma)
    h = np.linalg.inv(-a)
    assert np.linalg.eigvalsh(h.T @ np.linalg.solve(c, h))[-1] == pytest.approx(snr)
    _, vectors = np.linalg.eigh(c)
    tangent = np.outer(I[1], vectors[:, -1])
    assert ep.path_rate(c, tangent) == pytest.approx(rate)


def test_adversarial_real_and_complex_drift_bounds():
    def check_bounds(a, c, margin, sigma):
        max_snr, max_rate = ep.optimal_bounds(margin, sigma)
        h = np.linalg.inv(-a)
        snr = np.linalg.eigvalsh(h.T @ np.linalg.solve(c, h))[-1]
        rate = np.linalg.eigvalsh(c)[-1]/2
        assert snr <= max_snr*(1+1e-9)
        assert rate <= max_rate*(1+1e-9)
        return max(snr/max_snr, rate/max_rate)

    rng = np.random.default_rng(510)
    # Include matrices close to coalescence, a large decay split, or strong rotation.
    for _ in range(450):
        margin = 10**rng.uniform(-1, 1)
        w = margin * 10**rng.uniform(-2, 1)
        if rng.random() < .5:
            m = margin
            d = w * (1 - 10**rng.uniform(-7, 0))
        else:
            m = margin * (1 + 10**rng.uniform(-5, 1))
            d = np.hypot(m - margin, w)
        a = np.array([[d-m, w], [-w, -d-m]])
        rot, _ = np.linalg.qr(rng.normal(size=(2, 2)))
        a = rot @ a @ rot.T
        c = lyapunov(a)
        sigma = production(a, c)
        assert sigma == pytest.approx(2*w*w/m, rel=2e-8)
        check_bounds(a, c, margin, sigma)

    # Draw all four entries independently and condition only on stability.
    # Both spectral types should include examples well below both optima.
    interior = set()
    for a in rng.normal(size=(2000, 2, 2)):
        poles = np.linalg.eigvals(a)
        margin = -poles.real.max()
        if margin <= 0:
            continue
        c = lyapunov(a)
        sigma = production(a, c)
        if check_bounds(a, c, margin, sigma) < .99:
            interior.add("complex" if poles.imag.any() else "real")
    assert interior == {"real", "complex"}


def test_whitening_anisotropic_bath():
    root = np.diag([.5, 3.])
    a = ep.sensor(1.5, -.1)
    physical = solve_continuous_lyapunov(a, -2*root@root.T)
    inv = np.linalg.inv(root)
    whitened = ep.covariance(9., -.1/6)
    np.testing.assert_allclose(inv @ physical @ inv.T, whitened)
    reference = np.trace(np.linalg.solve(root@root.T, ep.LINK @ physical @ ep.LINK.T))/2
    assert ep.path_rate(whitened, inv @ ep.LINK @ root) == pytest.approx(reference)


def test_score_variances_from_exact_stationary_transitions():
    initial, transition = ep.simulate_scores(2, 0, step=.1, count=100000, seed=512)
    assert initial == pytest.approx(ep.link_information(2, 0), rel=.03)
    assert transition == pytest.approx(ep.sampled_rate(2, 0, .1), rel=.02)


def test_narrow_rotational_peak_and_small_time_increments():
    assert ep.integrated_rate(ep.sensor(500, -500)) == pytest.approx(.5)
    assert ep.sampled_rate(2, 0, 1e-12) == pytest.approx(1.5, abs=1e-11)
    assert ep.integrated_rate(ep.sensor(1, .99999)) == pytest.approx(
        ep.path_rate(ep.covariance(1, .99999)), rel=1e-9)
