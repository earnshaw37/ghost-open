#!/usr/bin/env python3
"""Independent checks of feedback, detailed balance, and driven responses."""

import json
from math import atanh, log, pi, sqrt

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm

from ghost_open.adaptation import (
    Feedback, ReceptorMemory, active_rings, experiment, jump_entropy_rate,
    ring_response, tuned_ring, unstable_plant_area,
)


@pytest.mark.parametrize("loop", [
    Feedback(1, 0.5, -0.5, 1), Feedback(1, 10, 10, 1),
    Feedback(1.2, 2, 0.3, 0.1), Feedback(2, 1, 3, 0), Feedback(1, 0, 3, 2),
])
def test_bode_and_stationary_current(loop):
    assert abs(sum(loop.areas())) < 1e-9
    a, b, c, d = loop.a, loop.b, loop.c, loop.d
    decay = np.array([[a, b], [-c, d]])
    cov = loop.covariance()
    velocity = np.linalg.inv(cov) - decay
    assert_allclose(np.trace(velocity @ cov @ velocity.T), loop.entropy_rate, atol=1e-12)
    integrated = quad(loop.intrinsic_psd, 0, np.inf, epsabs=1e-11, epsrel=1e-11)[0] / pi
    assert_allclose(integrated, cov[0, 0], atol=1e-10)
    for omega in (0.01, 0.5, 2, 10, 100):
        resolvent = np.linalg.inv(decay + 1j * omega * np.eye(2))
        assert_allclose(loop.intrinsic_psd(omega), 2 * sum(abs(resolvent[0])**2))
        assert_allclose(loop.power(omega), abs((a + 1j * omega) * resolvent[0, 0])**2)
    if loop.gain > 0:
        assert loop.power(0) < 1
        assert_allclose(loop.power(loop.crossing), 1)
        assert loop.entropy_rate >= 4 * loop.gain / (a + d) - 1e-12
        assert loop.high_band_excess() > 0
        assert loop.power(loop.peak_frequency()) >= loop.power(np.logspace(-2, 3, 500)).max()
    if loop.gain == 0:
        with pytest.raises(ValueError):
            _ = loop.crossing


def test_bode_hypotheses_and_high_band_noise():
    assert_allclose(unstable_plant_area(), pi, atol=1e-11)
    # Relative degree one: L=2/(s+1), closed-loop stable.
    relative_one = quad(lambda w: 0.5 * np.log1p(-8 / (w**2 + 9)), 0, np.inf)[0]
    assert_allclose(relative_one, -pi, atol=1e-11)
    with pytest.raises(ValueError):
        Feedback(1, 1, -1, 1)
    driven = Feedback(1, 10, 10, 1)
    assert_allclose(driven.peak_frequency(), sqrt(103))
    assert_allclose(driven.power(sqrt(103)), 26)
    assert_allclose(driven.high_band_excess(), 0.3990013162811543)
    assert_allclose(Feedback(1, 2, 3, 0).power(0), 0)


def test_bandwidth_frontier_and_fluctuation_response():
    for b in (.01, .1, 1., 5., 20.):
        loop = Feedback(1, b, b, 1)
        assert_allclose(loop.power(loop.peak_frequency()), 1 + b*b/4)
        assert_allclose(loop.entropy_rate, 4*(loop.crossing**2-1), atol=1e-12)
        decay = np.array([[1, b], [-b, 1]])
        impulse = expm(-.3*decay)
        negative_derivative = decay @ impulse @ loop.covariance()
        assert_allclose(negative_derivative[0, 0] - impulse[0, 0],
                        b*np.exp(-.3)*np.sin(.3*b))


def test_reversible_markov_spectral_bounds():
    rng = np.random.default_rng(107)
    for n in (3, 7, 23):
        mass = rng.uniform(0.1, 1, n)
        mass /= mass.sum()
        flow = rng.random((n, n))
        q = (flow + flow.T) / mass[:, None]
        q -= np.diag(q.sum(axis=1))
        x, z = rng.normal(size=(2, n))
        x -= mass @ x
        x /= sqrt(mass @ x**2)
        z -= mass @ z
        z -= (mass @ (x * z)) * x
        z /= sqrt(mass @ z**2)
        steps = np.array([x - expm(q * t) @ x for t in np.geomspace(1e-5, 0.25, 19)])
        assert np.all(np.diff(steps @ (mass * x)) > -1e-12)
        for rho in (-1, -0.7, 0, 0.4, 1):
            y = rho * x + sqrt(1 - rho**2) * z
            response = steps @ (mass * y)
            assert np.max(abs(response - rho / 2)) <= 0.5 + 1e-12


def test_frozen_component_is_invisible_to_a_step():
    # Three closed classes and a nonconstant observable of the class label.
    q = np.kron(np.eye(3), np.array([[-1., 1.], [1., -1.]]))
    x = np.repeat([-1., 0., 1.], 2)
    assert np.var(x) > 0
    assert_allclose(expm(2 * q) @ x, x)


@pytest.mark.parametrize("rho", [-1., -.57, 0., .91, 1.])
def test_both_sharp_envelopes_with_binary_modes(rho):
    # Independent spins with well separated decay rates. A third spin is frozen.
    flip = np.array([[-.5, .5], [.5, -.5]])
    q = np.kron(40*flip, np.eye(4)) + np.kron(np.eye(2), np.kron(1e-10*flip, np.eye(2)))
    fast, slow, frozen = 2*np.indices((2, 2, 2)).reshape(3, -1) - 1
    step = np.eye(8) - expm(q)
    for f, g, limit in ((fast, slow, (rho+1)/2), (slow, fast, (rho-1)/2)):
        x = sqrt((1+rho)/2)*f + sqrt((1-rho)/2)*g
        y = sqrt((1+rho)/2)*f - sqrt((1-rho)/2)*g
        assert x @ y / 8 == pytest.approx(rho)
        assert y @ step @ x / 8 == pytest.approx(limit, abs=2e-10)
    common = sqrt(abs(rho))*frozen
    x = common + sqrt((1-abs(rho))/2)*(fast+slow)
    y = np.sign(rho)*common + sqrt((1-abs(rho))/2)*(fast-slow)
    assert x @ y / 8 == pytest.approx(rho)
    assert y @ (x-common) / 8 == pytest.approx(0., abs=1e-14)
    assert y @ step @ x / 8 == pytest.approx((1-abs(rho))/2, abs=2e-10)


@pytest.mark.parametrize("h", [-1.3, 0.002, 0.9])
def test_receptor_exact_finite_steps_against_four_states(h):
    model = ReceptorMemory(memory_rate=0.2, correlation=0.65)
    tau = model.correlation
    j = atanh(tau)
    r = np.array([-1., -1., 1., 1.])
    m = np.array([-1., 1., -1., 1.])
    y = r - m / tau
    initial = np.exp(j * r * m)
    initial /= initial.sum()
    mass = initial * np.exp(h * r)
    mass /= mass.sum()
    q = np.zeros((4, 4))
    for i in range(4):
        q[i, i ^ 2] = model.receptor_rate * (1 - r[i] * np.tanh(j * m[i] + h)) / 2
        q[i, i ^ 1] = model.memory_rate * (1 - m[i] * tau * r[i]) / 2
    q -= np.diag(q.sum(axis=1))
    assert_allclose(mass[:, None] * q, (mass[:, None] * q).T)
    assert_allclose(jump_entropy_rate(q, mass), 0, atol=1e-14)
    assert_allclose(mass @ y, 0, atol=1e-14)
    assert_allclose(initial @ (r * y), 0, atol=1e-14)
    assert_allclose(initial @ np.log(initial / mass), np.log(np.cosh(h)), atol=1e-14)
    for t in (0.1, 1, 15):
        assert_allclose(initial @ expm(t * q) @ y, model.finite_step(t, h), atol=1e-14)


def test_scale_separation_approaches_but_does_not_exceed_half():
    peaks = []
    for rate in (1, 1e-2, 1e-4, 1e-6):
        model = ReceptorMemory(memory_rate=rate)
        peak_time = model.peak_time()
        peak = model.normalized_step(peak_time)
        assert 0 < peak < 0.5
        assert model.normalized_step(peak_time / 2) < peak
        assert model.normalized_step(peak_time * 2) < peak
        assert_allclose(model.finite_step(peak_time, 1e-5) / 1e-5, peak, rtol=1e-8)
        peaks.append(peak)
    assert min(np.diff(peaks)) > 0 and peaks[-1] > 0.49999


def test_driven_rings_fixed_symmetric_prefactors():
    q, mass, x, y = active_rings()
    assert_allclose(mass @ q, 0, atol=1e-14)
    assert_allclose(np.array([x, y]) @ mass, 0, atol=1e-15)
    assert_allclose((np.array([x, y]) * mass) @ np.array([x, y]).T, np.eye(2), atol=1e-15)
    expected_rate = (1 - 1 / 48**2) * (1 + 1e-4) * 3 * log(7) / 8
    assert_allclose(jump_entropy_rate(q, mass), expected_rate)
    for field in (-0.01, 0.01):
        perturbed = active_rings(field)[0]
        mask = q > 0
        assert_allclose((perturbed * perturbed.T)[mask], (q * q.T)[mask])
        for i in (0, 3):
            ring = np.arange(i, i + 3)
            successor = np.roll(ring, -1)
            affinity = np.log(perturbed[ring, successor] / perturbed[successor, ring]).sum()
            assert_allclose(affinity, 3 * log(7))
        # Equal conditional laws on both copies remain stationary at finite h.
        block = perturbed[:3, :3].copy()
        block[0, 0] += 1e-3
        law = np.linalg.solve(np.ones((3, 3)) - block.T, np.ones(3))
        full = np.tile(law / 2, 2)
        assert_allclose(full @ perturbed, 0, atol=1e-13)
        assert_allclose(full @ y, 0, atol=1e-13)
    for time in (0.01, 1.0):
        response, dc = ring_response(time)
        assert_allclose(dc, 0, atol=1e-10)
        eps = 1e-5
        diff = expm(time * active_rings(eps)[0]) - expm(time * active_rings(-eps)[0])
        assert_allclose(response, mass @ diff @ np.array([x, y]).T / (2 * eps), atol=1e-6)
    assert ring_response(0.01)[0][0] > 0.48
    assert ring_response(1.0)[0][1] < -3.3


def test_tuned_ring_stationary_current_and_finite_response():
    initial = np.full(4, 0.25)
    for h in (-0.0399, -0.01, 0.0, 0.01, 0.0399):
        q, mass, x, y = tuned_ring(h)
        assert_allclose(mass @ q, 0, atol=2e-15)
        assert_allclose(mass @ np.array([x, y]).T, 0, atol=1e-15)
        assert_allclose(jump_entropy_rate(q, mass), 2 * log(3))
    eps = 1e-5
    obs = np.array([x, y]).T
    diff = expm(tuned_ring(eps)[0] / 4) - expm(tuned_ring(-eps)[0] / 4)
    expected = 5 * np.exp(-1) * np.sin(0.5) / sqrt(2)
    assert_allclose(initial @ diff @ obs / (2 * eps), expected, atol=2e-8)
    assert min(initial @ expm(tuned_ring(0.01)[0] / 4) @ obs / 0.01) > 0.5


def test_fixed_transition_state_energies_preserve_steady_self_response():
    q, mass, x, _ = tuned_ring()
    h = .015
    perturbed = q * np.exp(-h*x[:, None])
    tilted = mass * np.exp(h*x)
    tilted /= tilted.sum()
    assert_allclose(tilted @ perturbed, 0., atol=1e-15)
    assert tilted @ x > 0
    assert jump_entropy_rate(perturbed, tilted) > 0


def test_report_serializes_without_nan():
    json.dumps(experiment(), allow_nan=False)
