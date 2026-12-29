#!/usr/bin/env python3
"""[Numerical / Stochastic Observation] Regression and adversarial checks for 3."""

from itertools import combinations, permutations, product

import numpy as np
import pytest
from numpy.testing import assert_allclose

from ghost_open import adaptation, clocks, reporters as rep


def test_stationary_ou_requires_stability_and_matching_psd_noise():
    eye = np.eye(2)
    for a in (eye, [[0, -1], [1, 0]], np.ones((2, 3)), np.diag([-1, np.nan])):
        with pytest.raises(ValueError):
            rep.stationary_ou(a, 2 * eye)
    for q in (np.eye(3), [[1, 1], [0, 1]], [[1, 2], [2, 1]], np.diag([1, np.inf])):
        with pytest.raises(ValueError):
            rep.stationary_ou(-eye, q)
    # Singular diffusion is allowed, including perfectly correlated driving.
    assert_allclose(rep.stationary_ou(-eye, np.ones((2, 2))), np.full((2, 2), 0.5))


def test_markov_spectrum_requires_transposing_row_generators():
    q, pi, u, _ = adaptation.active_rings()
    for row, law, readout in (
        (q, pi, u),
        (clocks.three_state_generator([3, 3, 12, 1, 4, 1]), np.array([4, 4, 1]) / 9,
         np.array([1, 1, -8])),
    ):
        with pytest.raises(ValueError, match="column"):
            rep.markov_spectrum(row, law, 1)
        s = rep.markov_spectrum(row.T, law, 1)
        assert_allclose(readout @ s @ readout, clocks.scalar_psd(row, readout, 1))


def test_markov_spectrum_checks_rates_and_stationary_law():
    for g in (np.ones(2), np.zeros((2, 3)), [[1, -1], [-1, 1]], np.diag([np.nan, 0])):
        with pytest.raises(ValueError, match="column"):
            rep.markov_spectrum(g, [0.5, 0.5], 1)
    g = np.array([[-1, 2], [1, -2]])
    for law in ([1], [[2/3], [1/3]], [2, 1], [0.5, 0.5], [-1, 2], [np.nan, 0]):
        with pytest.raises(ValueError, match="column"):
            rep.markov_spectrum(g, law, 1)
    # A transient state may have zero stationary mass.
    assert_allclose(rep.markov_spectrum([[0, 1], [0, -1]], [1, 0], 0), 0)


@pytest.mark.parametrize("rho,times", [
    (0.75, (0.5, 2)), (-0.6, (0.2, 0.8)), (0.6, (0.8, 0.2)),
    (0.0, (0.2, 1.1)), (0.4, (2, 2)),
])
def test_reporter_curl_and_path_rate(rho, times):
    p, q = 1 / np.array(times)
    for rate in (0.3, 1, 2):
        a, noise, cov = rep.reporter_ou(rate, rho, times)
        omega = rho * (p / (rate + p) - q / (rate + q)) / sum(times)
        assert_allclose(cov[:2, 2:], [[0, omega], [-omega, 0]], atol=2e-14)
        kl0, kl_rate = rep.path_kl(a, noise, cov, [1, 1, -1, -1])
        assert_allclose(kl_rate, rho**2 / (1 - rho**2) * (p - q)**2 / (p + q),
                        atol=1e-13)
        if omega == 0:
            assert abs(kl0) < 1e-13
        else:
            assert kl0 > 0
        for w in (-3.2, 0, 1.2):
            s = rep.ou_spectrum(a, noise, w)
            expected = 2 * rate * rho / (rate**2 + w**2)
            expected /= (1 + 1j * w * times[0]) * (1 - 1j * w * times[1])
            assert_allclose(s[0, 1], expected, atol=1e-13)


def test_signed_cross_spectrum_cancellation():
    # Independent U,V of unit variance, then z1 from U+V, z2 from U-5V/4.
    a = np.array([[-1, 0, 0, 0], [0, -2, 0, 0],
                  [1, 1, -1, 0], [0.5, -0.625, 0, -0.5]])
    noise = np.diag([2, 4, 0, 0])
    cov = rep.stationary_ou(a, noise)
    assert abs((cov @ a.T)[2, 3]) < 1e-14
    assert abs(rep.ou_spectrum(a, noise, 1)[2, 3]) < 1e-14
    assert abs(rep.ou_spectrum(a, noise, 2)[2, 3].imag) > 1e-4


def test_two_physical_models_have_the_same_output():
    rng = np.random.default_rng(2451)
    for n in (2, 3, 5):
        for _ in range(6):
            m = rng.normal(size=(n, n))
            c = np.eye(n) + m @ m.T
            lam = rng.uniform(0.5, 2)
            rates = rng.uniform(0.2, 4, size=n)
            p = np.diag(rates)
            a0, q0 = -lam * np.eye(n), 2 * lam * c
            a1, q1 = -p, 2 / lam * p @ c @ p
            k1 = rep.stationary_ou(a1, q1)
            assert rep.path_kl(a0, q0, c, [1] * n)[1] < 1e-20
            assert rep.path_kl(a1, q1, k1, [1] * n)[1] > 1e-10
            assert abs((k1 @ a1.T - a1 @ k1)[0, 1]) > 1e-10
            for w in (-11, -1, 0, 0.2, 3):
                s0 = rep.ou_spectrum(a0, q0, w)
                s1 = rep.ou_spectrum(a1, q1, w)
                z0 = rep.observed(s0, rates / (rates + 1j * w))
                z1 = rep.observed(s1, np.full(n, lam / (lam + 1j * w)))
                assert_allclose(z0, z1, atol=5e-14)
                for indices in combinations(range(n), 3):
                    loop = rep.triad(s1, indices)
                    assert abs(loop.imag) < 2e-14 * abs(loop)


def test_reversible_random_graphs_filters_and_noises():
    rng = np.random.default_rng(6624)
    for n in range(3, 9):
        for _ in range(4):
            # Random reversible generator with a connected chain and extra edges.
            pi = rng.dirichlet(np.full(n, 4))
            edges = np.triu(rng.random((n, n)) < 0.4, 1)
            edges |= np.eye(n, k=1, dtype=bool)
            weights = edges * rng.uniform(0.05, 0.5, size=(n, n))
            generator = (weights + weights.T) / pi
            generator -= np.diag(generator.sum(axis=0))
            delays = rng.uniform(0, 6, size=(n, 3))
            strengths = rng.normal(size=(n, 3))
            tau = rng.uniform(0.05, 1, size=(n, 3))
            for w in (-10, -0.3, 0, 0.8, 4):
                s = rep.markov_spectrum(generator, pi, w)
                assert_allclose(s.imag, 0, atol=1e-13)
                h = (strengths * np.exp(-1j * delays * w) / (1 + 1j * w * tau)).sum(axis=1)
                z = rep.observed(s, h, rng.uniform(0, 10, size=n) / (1 + w**2))
                scale = (np.max(abs(s)) * np.max(abs(h))**2)**3
                for indices in combinations(range(n), 3):
                    loop = rep.triad(z, indices)
                    exact = np.prod(abs(h[list(indices)])**2) * rep.triad(s, indices)
                    assert abs(loop - exact) < 1e-13 * scale
                    assert abs(loop.imag) < 1e-12 * scale


def test_ring_direction_detection_and_filter_zero():
    for w in (-30, -3, -0.1, 0, 0.1, 3, 30):
        s = rep.ring_spectrum(3, 1, w)
        reverse = rep.ring_spectrum(1, 3, w)
        assert_allclose(s, reverse.conj(), atol=2e-15)
        if w == 3:
            assert_allclose(s[0, 1], (-16 + 6j) / 549)
            assert_allclose(rep.triad(s).imag, 8 / 549**2)
        assert np.sign(rep.triad(s).imag) == np.sign(w)
        h = np.exp(-1j * w * np.array([2, 3, 5])) / (1 + 1j * w * np.array([1, 2, 3]))
        z = rep.observed(s, h, [1e4, 1e-7, 1])
        assert_allclose(rep.triad(z), rep.triad(s) * np.prod(abs(h)**2), rtol=2e-13)
        h[2] = 0
        assert rep.triad(rep.observed(s, h)) == 0


def test_mixing_aliases_can_give_a_false_positive():
    delays = np.arange(3) / 3
    lines = [rep.observed(np.ones((3, 3)) * power, np.exp(-1j * w * delays))
             for power, w in ((1, np.pi / 2), (2, 5 * np.pi / 2))]
    for line in lines:
        assert abs(rep.triad(line).imag) < 1e-14
    assert_allclose(rep.triad(sum(lines)), -3j * np.sqrt(3))


@pytest.mark.parametrize("edge,expected_rate", [(0, 1 / 7), (1, 7 / 25)])
def test_irreversible_bridge_and_complete_graph(edge, expected_rate):
    a = -np.diag([1.0, 2.0, 4.0])
    q = np.array([[3, 1, edge], [1, 3, 1], [edge, 1, 3]], dtype=float)
    k = rep.stationary_ou(a, q)
    assert_allclose(rep.path_kl(a, q, k, [1] * 3)[1], expected_rate)
    for w in np.geomspace(1e-3, 1e3, 81):
        s = rep.ou_spectrum(a, q, w)
        assert s[0, 1].imag != 0 and s[1, 2].imag != 0
        assert (s[2, 0] == 0) == (edge == 0)
        expected = edge / np.prod(np.diag(a)**2 + w**2)
        assert_allclose(rep.triad(s), expected, rtol=2e-14)


@pytest.fixture(scope="module")
def report():
    return rep.experiment()


def test_fixed_seed_trajectory_scores_and_refinement(report):
    short = rep.trajectories(paths=1024)
    full = report
    assert_allclose(full["path_kl_intercept"], 18 / 35)
    assert_allclose(full["path_kl_rate"], 81 / 70)
    for key in ("omega", "z_pair_kl", "grid_rate"):
        se = full[key + "_se"]
        assert full[key] > 10 * se > 0
        assert abs(full[key + "_mc"] - full[key]) < 4 * se
        assert 0.25 < se / short[key + "_se"] < 0.5
    sequence = [rep.trajectories(paths=4, steps=4, dt=dt)["grid_rate"]
                for dt in (0.5, 0.25, 0.125, 0.0625, 0.03125)]
    assert np.all(np.diff(sequence) > 0)
    assert 0 < full["path_kl_rate"] - sequence[-1] < 0.02
    assert 0 < full["z_pair_kl"] < full["path_kl_intercept"] + 0.5 * full["path_kl_rate"]


def test_distinct_edges_and_all_deletions_match_enumeration():
    rng = np.random.default_rng(333)
    for n in (4, 5, 11):
        z = rng.normal(size=(2, n, 3)) + 1j*rng.normal(size=(2, n, 3))
        z[:, 1] = z[:, 0]  # Equal data at distinct indices must be retained.
        full, deleted, error = rep.loop_jackknife(z)

        def brute(indices):
            return np.mean([z[:, i, 0]*z[:, j, 1]*z[:, k, 2]
                            for i, j, k in permutations(indices, 3)], axis=0).imag

        expected = np.stack([brute(np.delete(np.arange(n), i)) for i in range(n)], axis=1)
        assert_allclose(full, brute(range(n)), atol=2e-14)
        assert_allclose(deleted, expected, atol=2e-14)
        assert_allclose(deleted.mean(axis=1), full, atol=2e-14)
        assert_allclose(error, np.sqrt((n-1)*expected.var(axis=1)))
        assert_allclose(rep.loop_jackknife(z.conj())[0], -full)


def test_rank_one_and_nongaussian_bias_exact_enumeration():
    # A common independent random phase makes these vectors proper and centered.
    z = np.array([[1, 1, 1], [1, 1j, 2]])
    edges = z * np.roll(z.conj(), -1, axis=-1)
    assert_allclose(edges.prod(axis=1), (abs(z)**2).prod(axis=1))
    target = edges.mean(axis=0).prod().imag
    assert target == 3/8
    for k in (4, 6):
        draws = edges[list(product(range(2), repeat=k))]
        plugin = draws.mean(axis=1).prod(axis=1).imag.mean()
        assert plugin == pytest.approx((1-1/k)*target)
        assert plugin < (1-1/k**2)*target
        assert rep.loop_jackknife(draws)[0].mean() == pytest.approx(target)


def test_proper_gaussian_plugin_bias_and_block_gram_law():
    rng = np.random.default_rng(312)
    s = rep.ring_spectrum(3, 1, 3) + 0.01*np.eye(3)
    target = rep.triad(s).imag
    for k in (2, 4, 10):
        if k >= 3:
            edges = rep._gaussian_edges(rng, s, k, (60000,))
        else:
            z = rep._white(rng, (60000, k, 3)) @ np.linalg.cholesky(s).T
            edges = (z * np.roll(z.conj(), -1, axis=-1)).mean(axis=1)
        plugin = edges.prod(axis=1).imag
        se = plugin.std(ddof=1)/np.sqrt(len(plugin))
        assert abs(plugin.mean() - (1-1/k**2)*target) < 4*se


def test_jump_bin_and_one_window_zero_power():
    # Integrate the exact finite-record covariance with the triangular lag weight.
    from scipy.integrate import quad_vec

    duration, f, g = 4, 0.8, 0.3
    omega = 2*np.pi/duration
    a, b = 1.5*(f+g), np.sqrt(3)*(f-g)/2

    def integrand(u):
        return (2/9 * (1-abs(u)/duration) * np.exp(-a*abs(u)-1j*omega*u)
                * np.cos(b*u+2*np.pi/3))

    expected, _ = quad_vec(integrand, -duration, duration)
    z = rep._ring_fourier(np.random.default_rng(360), 40000, duration, f, g)
    assert_allclose(z.sum(axis=1), 0, atol=2e-15)
    edges = z * np.roll(z.conj(), -1, axis=-1)
    assert_allclose(edges.prod(axis=1), np.prod(abs(z)**2, axis=1), atol=2e-16)
    assert (expected**3).imag > 0
    assert_allclose(edges.mean(axis=0), expected, atol=0.003)


def test_loop_test_inputs_and_degenerate_blocks():
    for bad in (np.ones((3, 3)), np.ones(4), np.zeros((4, 2)), np.full((8, 3), np.nan)):
        with pytest.raises(ValueError):
            rep.loop_test(bad)
    for level in (0, 1, np.nan):
        with pytest.raises(ValueError):
            rep.loop_test(np.ones((4, 3)), level)
    assert not rep.loop_test(np.zeros((4, 3)))
    assert not rep.loop_test(np.full((6, 3), 1j))


def test_fixed_seed_loop_calibration_and_power(report):
    data = report["inference"]
    alpha = data["alpha"]
    margin = 4*np.sqrt(alpha*(1-alpha)/data["trials"])
    for key in ("reversible_loop", "complete_loop"):
        assert np.all(abs(np.array(data[key])-alpha) < margin)
    for key in ("reversible_pair", "ring_loop"):
        assert np.all(np.diff(data[key]) > 0)
        assert data[key][-1] > .99
    assert data["ring_loop"][0] < .1
    assert data["single_window_max_abs_imag"] < 1e-16
    assert data["single_window_max_identity_error"] < 1e-16
