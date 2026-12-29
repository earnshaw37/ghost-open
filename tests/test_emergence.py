"""Independent stationary laws, first-passage equations and trajectories for study 6."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, exp, log, prod

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.linalg import expm
from scipy.special import logsumexp

from ghost_open import emergence as em
from ghost_open.emergence import (
    boundary_experiment, exchange_bounds, exchange_law, simulate_exchange, wall_law,
)


def test_redundant_copy_prior_and_exponentiated_information():
    def entropy(p):
        return -p*log(p)-(1-p)*log(1-p)

    data = em.intervention_example()
    assert data["uniform_micro"] == pytest.approx(entropy(5/12)-entropy(.25))
    assert data["uniform_macro"] == pytest.approx(log(2)-entropy(.25))
    assert data["stationary_micro"] == pytest.approx(data["stationary_macro"])
    gap = data["uniform_macro"]-data["uniform_micro"]
    assert exp(12*gap) == pytest.approx(5**5*7**7/6**12)
    assert gap > 0


def check_projection(data, decay, direction, lag):
    # Independent conditioning in site coordinates, including two lag steps.
    covariance = np.linalg.inv(decay)
    transition = expm(-lag*decay)
    sigma = direction @ covariance @ direction
    c = direction @ transition @ covariance @ direction / sigma
    d = direction @ transition @ transition @ covariance @ direction / sigma
    noise = covariance - transition @ covariance @ transition.T
    residual = direction @ noise @ direction / sigma
    full = (np.linalg.slogdet(covariance)[1]-np.linalg.slogdet(noise)[1])/2
    partial = (d-c*c)/(1-c*c)
    assert_allclose([data["scalar"], data["closure"], data["memory"], data["full"]],
                    [-.5*log(1-c*c), .5*log((1-c*c)/residual),
                     -.5*log(1-partial**2), full], atol=2e-12)
    assert data["share"] == pytest.approx(data["collective"]/full)


def test_all_coordinates_blocks_and_reflecting_edges():
    for n in (2, 5, 8):
        slow, fast, lag, diffusion = .4, 2.1, .6, .09
        decay = fast*np.eye(n) + (slow-fast)*np.ones((n, n))/n
        gradient = np.diff(np.eye(n), axis=0)
        path = slow*np.eye(n) + diffusion*n*n*gradient.T @ gradient
        for k in range(1, n+1):
            data = em.block_prediction(n, k, slow, fast, lag)
            check_projection(data, decay, np.arange(n) < k, lag)
            if k < n:
                assert data["scalar"] < data["collective"] < data["full"]
                assert 0 < data["memory"] < data["closure"]
            else:
                assert data["scalar"] == pytest.approx(data["collective"])
                assert data["closure"] == data["memory"] == 0
            local = em.path_prediction(n, k, slow, diffusion, lag)
            check_projection(local, path, np.eye(n)[k-1], lag)
            assert local["scalar"] < local["collective"]
            assert local["closure"] > 0


def test_multiplicity_and_the_two_decay_rates():
    small = em.block_prediction(20, 1, 1, 2, 1.)
    large = em.block_prediction(10**8, 1, 1, 2, 1.)
    assert large["share"] < 1e-5 < small["share"]
    for n in (100, 10000, 10**8):
        crossover = em.block_prediction(n, 1, 1, 2, log(n-1)/2)
        assert crossover["share"] == pytest.approx(.5, abs=.002)
        assert em.block_prediction(n, 1, 1, 2, log(n))["share"] > .99
    for n in (2, 20, 2000):
        lag, diffusion = 3., .2
        path = em.path_prediction(n, 1, .5, diffusion, lag)
        bound = exp(-8*diffusion*lag)/(1-exp(-24*diffusion*lag))
        assert 1-path["share"] <= bound
    a, b = [em.block_prediction(20, 5, .25, 2., lag) for lag in (24., 25.)]
    assert b["fast_to_slow_power"]/a["fast_to_slow_power"] == pytest.approx(exp(-3.5))
    assert b["closure"]/a["closure"] == pytest.approx(exp(-.5), rel=1e-5)
    equal = em.block_prediction(15, 1, 2., 2., .1)
    assert equal["share"] == pytest.approx(1/15)
    assert equal["closure"] == equal["memory"] == 0
    assert em.block_prediction(2, 1, 1, 2, 1000)["share"] == 1
    tiny = em.block_prediction(20, 1, 1, 3, 1e-18)
    assert 0 < tiny["scalar"] < tiny["collective"] < tiny["full"]


def test_stationary_sample_from_ou_innovations():
    rng = np.random.default_rng(611)
    n, k, lag = 8, 3, .8
    rates = np.array([.25, 2.])
    first = rng.normal(size=(80000, 2))/np.sqrt(rates)
    rho = np.exp(-rates*lag)
    second = first*rho + rng.normal(size=first.shape)*np.sqrt((1-rho*rho)/rates)
    coeff = np.sqrt([k/n, 1-k/n])
    empirical = np.corrcoef(first @ coeff, second @ coeff)[0, 1]
    data = em.block_prediction(n, k, *rates, lag)
    assert -.5*log(1-empirical**2) == pytest.approx(data["scalar"], abs=.009)


def test_distinct_recruiters_and_post_injury_fold():
    for n in (3, 7, 16):
        up, down = em.recruitment_rates(n, .1, 8., 1.)
        for i in range(n+1):
            assert up[i] == pytest.approx((n-i)*(.1 + 8*comb(i, 2)/comb(n-1, 2)))
            assert down[i] == i
    m = np.arange(1, 1001)/1000
    assert (em.repair_drift(m, 0, 3.999, 1) < 0).all()
    assert em.post_injury_roots(0, 1) == [0]
    assert em.post_injury_roots(4, 1) == [0, .5]
    for j in (4.000001, 5., 8., 100.):
        roots = em.post_injury_roots(j, 1.)
        assert_allclose(em.repair_drift(np.array(roots), 0, j, 1), 0, atol=1e-13)
        midpoints = (np.array(roots)+np.array(roots[1:]+[1]))/2
        assert_allclose(np.sign(em.repair_drift(midpoints, 0, j, 1)), [-1, 1, -1])
    for n in (100, 500, 2000):
        up, down = em.recruitment_rates(n, .1, 8., 1.)
        limiting = em.repair_drift(np.arange(n+1)/n, .1, 8., 1.)
        assert np.max(abs((up-down)/n-limiting)) < 8/n


@pytest.mark.parametrize("h", [0., 7/171, .3])
def test_detailed_balance_and_killed_generator_passage_times(h):
    n = 15
    params = h, 800/171, 1.
    up, down = em.recruitment_rates(n, *params)
    q = np.diag(up[:-1], 1) + np.diag(down[1:], -1) - np.diag(up+down)
    if h:
        log_mass = -n*em.landscape(n, *params)
        mass = np.exp(log_mass-logsumexp(log_mass))
        flux = mass[:, None]*q
        assert_allclose(flux, flux.T, atol=2e-15)
        assert_allclose(mass @ q, 0, atol=2e-15)
    else:
        assert not q[0].any()
        assert up[1] == 0
    for i in (0, 3, 9):
        times = np.linalg.solve(-q[i+1:, i+1:], np.ones(n-i))
        for start in range(i+1, n+1):
            assert em.log_escape_time(n, start, i, *params) == pytest.approx(
                log(times[start-i-1]), abs=1e-9)


def test_escape_exponent_beyond_float_range():
    params = 7/171, 800/171, 1.
    roots, barrier = em.scar_barrier(*params)
    assert_allclose(roots, [.05, .25, .7])
    h, j, mu = params

    def primitive(x):
        a = np.sqrt(h/j)
        return (-(1-x)*np.log(1-x) - x*np.log(x) + x*np.log((h+j*x*x)/mu)
                - 2*x + 2*a*np.arctan(x/a))

    assert barrier == pytest.approx(primitive(.7)-primitive(.25))
    for n in (100, 1000, 20000):
        start, target = 7*n//10, n//20
        log_time = em.log_escape_time(n, start, target, *params)
        phi = em.landscape(n, *params)
        assert 0 < barrier-(phi[n//4]-phi[start]) < 1/n
        assert 0 < log_time/n-barrier < 3/n
    assert log_time > log(np.finfo(float).max)
    assert em.log_escape_time(100, 90, 20, 0., 0., 2.) == pytest.approx(
        log(sum(1/(2*i) for i in range(21, 91))))


def test_inhibitor_pulse_vs_persistent_scar():
    times = np.linspace(0, 300, 3001)
    pulse = em.feedback_trajectory(0, 8, 1, 4, 32, [.3, 0], times)
    scar = em.feedback_trajectory(0, 8, 1, .5, 32, [.3, 0], times)
    assert pulse[0, :31].max() > .8
    assert pulse[0, -1] < 1e-10 and pulse[1, -1] < .0001
    assert_allclose(scar[:, -1], [.75, .375], atol=1e-5)
    for m, w in (pulse, scar):
        assert m.min() >= 0 and m.max() < 1 and w.min() >= 0
    small, _ = em.feedback_trajectory(0, 8, 1, 4, 32, [.12, 0], times)
    assert small.max() <= .12 + 1e-14
    assert_allclose(em.feedback_trajectory(0, 8, 1, 4, 32, [0, .5], times)[0], 0)


def test_feedback_hopf_and_cycles_from_both_sides():
    params = 6/5, 27., 33/5, 9/5
    times = np.linspace(0, 200, 4001)
    for tau in (2/3, 5/6, 1.):
        jacobian = np.array([[6/5, -1], [9/(5*tau), -1/tau]])
        poles = np.linalg.eigvals(jacobian)
        assert np.linalg.det(jacobian) == pytest.approx(3/(5*tau))
        assert_allclose(poles.real, (6/5-1/tau)/2, atol=1e-14)
        orbit = em.feedback_trajectory(*params, tau, [1/3, 3/5], [0., .1, .2])
        assert_allclose(orbit[:, -1], [1/3, .6])
    damped = em.feedback_trajectory(*params, 2/3, [.4, .6], times)
    assert_allclose(damped[:, -1], [1/3, .6], atol=1e-8)
    for kick in (.334, .6):
        m, w = em.feedback_trajectory(*params, 1., [kick, .6], times)
        assert m.min() > 0 and m.max() < 2/3 and w.min() > 0 and w.max() < 6/5
        for window in (m[-1600:-800], m[-800:]):
            assert np.ptp(window) == pytest.approx(.1967, abs=.001)
            crossings = np.flatnonzero((window[1:] > 1/3) & (window[:-1] <= 1/3))
            assert len(crossings) >= 5
            assert_allclose(np.diff(crossings)*.05, 7.07, atol=.06)


def test_reject_invalid_networks_and_missing_wells():
    for args in [(1, 1, 1, 2, 1), (4, 5, 1, 2, 1), (5., 1, 1, 2, 1),
                 (4, 3, 0, 2, 1), (4, 1, 1, np.inf, 1), (4, 1, 1, 2, 0)]:
        for model in (em.block_prediction, em.path_prediction):
            with pytest.raises(ValueError):
                model(*args)
    for params in ((0, 8, 1), (.1, 1, 1), (.5, 9, 1), (.01, 3.1, 1), (.1, 8, -1)):
        with pytest.raises(ValueError):
            em.scar_barrier(*params)
    for n, h, j in [(2, .1, 8), (3, 0, 1), (3, -.1, 8), (3, .1, np.nan)]:
        with pytest.raises(ValueError):
            em.landscape(n, h, j, 1)
    with pytest.raises(ValueError):
        em.log_escape_time(4, 1, 2, .1, 8, 1)
    for b, tau, initial, times in [(10, 1, [0, 0], [0, 1]), (1, 0, [0, 0], [0, 1]),
                                   (1, 2, [0, -1], [0, 1]), (1, 2, [0, 0], [1, 0])]:
        with pytest.raises(ValueError):
            em.feedback_trajectory(0, 8, 1, b, tau, initial, times)


def test_open_tasep_against_finite_stationary_equations():
    alpha = Fraction(1, 4)
    for n in range(1, 7):
        words = list(product((0, 1), repeat=n))
        q = np.zeros((len(words), len(words)))
        for i, x in enumerate(words):
            if not x[0]:
                q[i, words.index((1,)+x[1:])] += alpha
            if x[-1]:
                q[i, words.index(x[:-1]+(0,))] += alpha
            for k in range(n-1):
                if x[k:k+2] == (1, 0):
                    q[i, words.index(x[:k]+(0, 1)+x[k+2:])] += 1
        q -= np.diag(q.sum(axis=1))
        q[:, -1] = 1
        stationary = np.linalg.solve(q.T, np.eye(len(words))[-1])
        assert_allclose(stationary @ words, list(map(float, em.tasep_density(n, alpha))))
    rho = em.tasep_density(64, alpha)
    assert rho[1]-rho[0] != rho[32]-rho[31]
    assert_allclose(list(map(float, rho)), .25+.5*np.arange(1, 65)/65, atol=.012)
    with pytest.raises(ValueError):
        em.tasep_density(5, .5)


def test_wall_reflection_and_linear_profile():
    for n in (1, 2, 7, 32):
        mean, var, density = wall_law(n)
        positions = range(n+1)
        # Continuous-time endpoints have one jump clock each.
        moves = np.eye(n+1, k=1) + np.eye(n+1, k=-1)
        generator = moves - np.diag(moves.sum(axis=1))
        np.testing.assert_array_equal(np.ones(n+1) @ generator, np.zeros(n+1))
        assert mean == Fraction(sum(positions), n+1)
        assert var == sum((w-mean)**2 for w in positions)/(n+1)
        assert density == [Fraction(sum(w <= i for w in positions), n+1) for i in range(n)]


@pytest.mark.parametrize("r", [Fraction(1, 4), Fraction(2, 3), Fraction(1)])
def test_exchange_exact_enumeration_and_balance(r):
    for n in range(1, 8):
        words = list(product((0, 1), repeat=n))
        for m in range(n+1):
            energies = {x: sum(a > b for a, b in combinations(x, 2))
                        for x in words if sum(x) == m}
            weight = {x: r**e for x, e in energies.items()}
            for x in energies:
                for i in range(n-1):
                    if x[i:i+2] == (1, 0):
                        y = x[:i] + (0, 1) + x[i+2:]
                        assert weight[x] == r*weight[y]
            z, mean, var, density = exchange_law(n, m, r)
            assert z == sum(weight.values())
            assert z*mean == sum(weight[x]*e for x, e in energies.items())
            assert z*var == sum(weight[x]*(e-mean)**2 for x, e in energies.items())
            for i, value in enumerate(density):
                assert z*value == sum(w for x, w in weight.items() if x[i])
            if r < 1:
                mean_max, var_max, tail = exchange_bounds(r, 8)
                assert mean <= mean_max and var <= var_max
                assert sum(weight[x] for x, e in energies.items() if e >= 8)/z <= tail


def test_exchange_partition_product_and_uniform_control():
    r = Fraction(1, 4)
    for n, m in ((13, 5), (24, 18), (32, 16)):
        z, mean, var, density = exchange_law(n, m, r)
        assert z == prod((1-r**(n-m+j))/(1-r**j) for j in range(1, m+1))
        assert sum(density) == m and density == sorted(density)
        assert mean == m*n - m*(m-1)//2 - sum(i*d for i, d in enumerate(density, 1))
        assert mean < 1 and var < 1
        assert exchange_law(n, m, 1) == (
            comb(n, m), Fraction(m*(n-m), 2), Fraction(m*(n-m)*(n+1), 12),
            [Fraction(m, n)]*n,
        )
    mean, var, tail = exchange_bounds(r, 8)
    assert (mean, var) == (Fraction(16, 27), Fraction(320, 243))
    assert tail == pytest.approx(exp(2)/256)
    assert 0 < exchange_bounds(r, 2000)[2] < tail
    assert exchange_bounds(1-Fraction(1, 10**80), 8)[2] == 1


def test_exchange_gillespie_sojourn_averages():
    report = boundary_experiment()
    observed = report["gillespie"]
    expected = next(row for row in report["sweep"] if row["n"] == observed["n"])
    assert observed["mean_E"] == pytest.approx(expected["mean_E"], abs=.03)
    assert observed["variance_E"] == pytest.approx(expected["variance_E"], abs=.1)
    assert sum(observed["density"]) == pytest.approx(observed["m"])
    np.testing.assert_allclose(observed["density"], expected["density"], atol=.01)
    # On two sites the event chain alternates, so an unweighted mean would give 1/2.
    mean, var, density = simulate_exchange(2, 1, 4, 1, duration=4000, seed=614)
    assert mean == pytest.approx(.2, abs=.02)
    assert var == pytest.approx(mean*(1-mean))
    np.testing.assert_allclose(density, [mean, 1-mean])
    assert simulate_exchange(2, 2, 4, 1, duration=1, seed=0) == (0, 0, [1, 1])


def test_exchange_domain_checks():
    for args in [(0, 0, 1), (4, 5, 1), (4, 1.5, 1), (4, 1, 0), (4, 1, np.nan)]:
        with pytest.raises(ValueError):
            exchange_law(*args)
    for r, k in [(1, 1), (.5, -1), (.5, .25)]:
        with pytest.raises(ValueError):
            exchange_bounds(r, k)
    for p, q, duration in [(1, 2, 5), (1, 0, 5), (np.inf, 1, 1), (1, 1, 0)]:
        with pytest.raises(ValueError):
            simulate_exchange(4, 2, p, q, duration=duration, seed=0)
