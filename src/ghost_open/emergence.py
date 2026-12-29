"""Stationary prediction, cooperative recruitment and local exchange in study 6.

Information is in nats. Chain indices count active cells or particles. Site
numbers in the reflecting diffusion run from 1 to n.
"""

from fractions import Fraction
from math import comb, exp, isfinite, log, sqrt
from numbers import Integral, Real
from random import Random
from sys import float_info

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def _real(x):
    return isinstance(x, Real) and not isinstance(x, bool) and isfinite(x)


def _integer(x):
    return isinstance(x, Integral) and not isinstance(x, bool)


def intervention_example() -> dict:
    """One noisy copy bit, with two redundant microscopic labels for zero."""
    kernel = np.array([[3/8, 3/8, 1/4], [3/8, 3/8, 1/4], [1/8, 1/8, 3/4]])
    partition = np.array([[1., 0.], [1., 0.], [0., 1.]])
    macro = kernel[[0, 2]] @ partition
    stationary = np.array([.25, .25, .5])

    def information(prior, transition):
        return float(np.sum(prior[:, None] * transition * np.log(transition/(prior @ transition))))

    return {"stationary_micro": information(stationary, kernel),
            "stationary_macro": information(stationary @ partition, macro),
            "uniform_micro": information(np.full(3, 1/3), kernel),
            "uniform_macro": information(np.full(2, .5), macro)}


def _prediction(rates, multiplicities, weights, lag):
    """Independent modes, with total scalar variance weights per eigenspace."""
    x = rates*lag
    rho = np.exp(-x)
    noise = -np.expm1(-2*x)
    info = .5*np.log1p(rho**2/noise)
    # Factor out the slow exponential before taking a share at long lags.
    scaled = np.ones_like(x)
    small = x < 18
    scaled[small] = 2*info[small]*np.exp(2*x[small])
    gap = (rates-rates[0])*lag
    relative = np.exp(-2*gap)
    share = scaled[0]/(multiplicities @ (relative*scaled))

    c = weights @ rho
    delta = -np.expm1(-gap)
    hidden = rho[0]**2 * (weights @ (delta - weights @ delta)**2)
    innovation = weights @ noise
    residual = innovation + hidden
    return {"collective": float(info[0]), "full": float(multiplicities @ info),
            "share": float(share), "scalar": float(.5*np.log1p(c*c/residual)),
            "slow_weight": float(weights[0]),
            "fast_to_slow_power": float(weights[1:] @ relative[1:] / weights[0]),
            "closure": float(.5*np.log1p(hidden/innovation)),
            "memory": float(-.5*np.log1p(-(hidden/residual)**2))}


def block_prediction(n, k, slow, fast, lag) -> dict:
    """Any block of k sites in the exchangeable network, with bath covariance 2I."""
    if not (_integer(n) and _integer(k) and n >= 2 and 1 <= k <= n):
        raise ValueError("require n >= 2 and an integer block size in [1,n]")
    if not (all(map(_real, (slow, fast, lag))) and 0 < slow <= fast and lag > 0):
        raise ValueError("require positive lag and finite 0 < slow <= fast")
    variance = np.array([k/slow, (n-k)/fast])
    return _prediction(np.array([slow, fast], dtype=float), np.array([1, n-1]),
                       variance/variance.sum(), lag)


def path_prediction(n, site, slow, diffusivity, lag) -> dict:
    """Reflecting nearest-neighbor diffusion at mesh 1/n, sampled at one site."""
    if not (_integer(n) and _integer(site) and n >= 2 and 1 <= site <= n):
        raise ValueError("require n >= 2 and an integer site in [1,n]")
    if not all(_real(v) and v > 0 for v in (slow, diffusivity, lag)):
        raise ValueError("positive decay, diffusivity and lag required")
    theta = np.pi*np.arange(n)/n
    rates = slow + 4*diffusivity*n*n*np.sin(theta/2)**2
    projections = 2*np.cos((site-.5)*theta)**2
    projections[0] = 1.
    variance = projections/rates
    return _prediction(rates, np.ones(n), variance/variance.sum(), lag)


def _check_rates(h, j, mu):
    if not (all(map(_real, (h, j, mu))) and h >= 0 and j >= 0 and mu > 0):
        raise ValueError("finite h,j >= 0 and mu > 0 required")


def repair_drift(m, h, j, mu):
    """Limiting fraction drift at basal input h and recruitment strength j."""
    return (1-m)*(h+j*m*m) - mu*m


def post_injury_roots(j, mu):
    """Distinct equilibria on [0,1] at h=0, in increasing order."""
    _check_rates(0, j, mu)
    if j < 4*mu:
        return [0.]
    if j == 4*mu:
        return [0., .5]
    high = (1+sqrt(1-4*mu/j))/2
    return [0., (mu/j)/high, high]


def recruitment_rates(n, h, j, mu):
    """Total upward and downward jump rates at each active count 0,...,n."""
    _check_rates(h, j, mu)
    if not _integer(n) or n < 3:
        raise ValueError("at least three cells required for distinct recruiters")
    i = np.arange(n+1, dtype=float)
    up = (n-i)*(h+j*i*(i-1)/((n-1)*(n-2)))
    return up, mu*i


def landscape(n, h, j, mu):
    """Finite potential per cell with Phi_N(0)=0 for the irreducible chain."""
    up, down = recruitment_rates(n, h, j, mu)
    if h == 0:
        raise ValueError("positive leak required for a full-support stationary law")
    return np.r_[0., np.cumsum(np.log(down[1:]) - np.log(up[:-1]))/n]


def log_escape_time(n, start, target, h, j, mu):
    """Log mean time to hit a lower count, including the absorbing case h=0."""
    up, down = recruitment_rates(n, h, j, mu)
    if not (_integer(start) and _integer(target) and 0 <= target < start <= n):
        raise ValueError("integer counts must satisfy 0 <= target < start <= n")
    # T_i - T_{i-1} = (1 + up_i (T_{i+1} - T_i))/down_i.
    # Accumulate positive summands in log space, even above exp's range.
    log_up = np.full(n+1, -np.inf)
    np.log(up, out=log_up, where=up > 0)
    log_down = np.log(down[1:])
    difference = total = -np.inf
    for i in range(n, target, -1):
        difference = np.logaddexp(0., log_up[i]+difference) - log_down[i-1]
        if i <= start:
            total = np.logaddexp(total, difference)
    return float(total)


def scar_barrier(h, j, mu):
    """Three simple equilibria and the continuum escape exponent at h > 0."""
    _check_rates(h, j, mu)
    if h == 0 or j <= 3*(mu+h):
        raise ValueError("positive leak and two distinct turning points required")
    delta = sqrt(1-3*(mu+h)/j)
    left, right = (1-delta)/3, (1+delta)/3

    def f(m):
        return repair_drift(m, h, j, mu)

    if not f(left) < 0 < f(right):
        raise ValueError("two stable wells separated by a simple saddle required")
    low = brentq(f, 0, left)
    saddle = brentq(f, left, right)
    high = brentq(f, right, 1)
    barrier, _ = quad(lambda m: log((1-m)*(h+j*m*m)/(mu*m)), saddle, high)
    return [low, saddle, high], barrier


def feedback_trajectory(h, j, mu, b, tau, initial, times):
    """Integrate the capped inhibitor model from a post-stimulus state at time zero."""
    _check_rates(h, j, mu)
    if not (_real(b) and 0 <= b <= 9 and _real(tau) and tau > 0):
        raise ValueError("require 0 <= gain <= 9 and a positive inhibitor time")
    initial, times = np.asarray(initial), np.asarray(times)
    if (initial.shape != (2,) or not all(map(_real, initial)) or
            not 0 <= initial[0] <= 1 or initial[1] < 0):
        raise ValueError("initial state requires m in [0,1] and w >= 0")
    if (times.ndim != 1 or times.size < 2 or not all(map(_real, times)) or
            times[0] != 0 or not np.all(np.diff(times) > 0)):
        raise ValueError("increasing finite times starting at zero required")

    # At zero input integrate log(m). Otherwise a rapidly decaying positive
    # fraction can acquire a spurious oscillation about zero at solver tolerance.
    initial, times = initial.astype(float), times.astype(float)
    if h == 0:
        if initial[0] == 0:
            return np.array([np.zeros_like(times), initial[1]*np.exp(-times/tau)])
        initial[0] = log(initial[0])

    def rhs(_, state):
        x, w = state
        if h == 0:
            m = exp(x)
            removal = 9 if w >= 9*m else w/m
            return j*m*(1-m) - mu - removal, (b*m-w)/tau
        return repair_drift(x, h, j, mu) - min(w, h+9*x), (b*x-w)/tau

    solution = solve_ivp(rhs, (0., times[-1]), initial, t_eval=times,
                         method="DOP853", rtol=1e-10, atol=1e-12)
    if not solution.success:
        raise RuntimeError(solution.message)
    if h == 0:
        solution.y[0] = np.exp(solution.y[0])
    return solution.y


def _sector(n, m):
    if not all(map(_integer, (n, m))):
        raise ValueError("integer site and particle counts required")
    if n < 1 or not 0 <= m <= n:
        raise ValueError("require n >= 1 and 0 <= m <= n")
    return int(n), int(m)


def _ratio(r):
    if isinstance(r, bool) or not isinstance(r, Real) or not 0 < r <= 1:
        raise ValueError("require 0 < r <= 1")
    return r if isinstance(r, Fraction) else Fraction(float(r))


def wall_law(n):
    """Mean and variance of W and site occupancies for W zeros then N-W ones.

    The continuous-time wall jumps at unit rate to each available neighbor.
    """
    n, _ = _sector(n, 0)
    density = [Fraction(i, n+1) for i in range(1, n+1)]
    return Fraction(n, 2), Fraction(n*(n+2), 12), density


def exchange_law(n, m, r):
    """Exact Z, mean and variance of inversions and site occupancies.

    The fixed-m law on n sites has weight r**E for each word, E counting
    all pairs 10 in order. Pass a Fraction to specify a rational bias.
    """
    n, m = _sector(n, m)
    r = _ratio(r)
    zeros = n - m
    # For i zeros and j ones, store the sums of (1, E, E²) times r**E.
    table = {}
    for i in range(zeros+1):
        for j in range(m+1):
            if not i or not j:
                table[i, j] = (Fraction(1), Fraction(0), Fraction(0))
                continue
            # A final 1 adds no inversions. A final 0 adds j.
            a, b, c = table[i, j-1]
            u, v, w = table[i-1, j]
            t = r**j
            table[i, j] = (a + t*u, b + t*(v+j*u), c + t*(w+2*j*v+j*j*u))

    z, first, second = table[zeros, m]
    density = [Fraction(0)] * n
    for i in range(zeros+1):
        for j in range(m):
            # Mark a 1 after i zeros and j ones. Each of these j+1 ones
            # precedes every zero of the suffix.
            cross = (j+1)*(zeros-i)
            density[i+j] += table[i, j][0] * r**cross * table[zeros-i, m-j-1][0]
    return z, first/z, second/z - (first/z)**2, [value/z for value in density]


def exchange_bounds(r, k):
    """Uniform upper bounds on E's mean, variance and Pr(E >= k), 0 < r < 1."""
    r = _ratio(r)
    if r == 1 or not _integer(k) or k < 0:
        raise ValueError("require r < 1 and an integer k >= 0")
    # Bound Z(sqrt(r)) by Euler's infinite partition product.
    s = sqrt(r)
    # Fall back to 1 at rounded endpoints and avoid reporting zero after
    # underflow. Clip the log bound before converting a large k to float.
    tail = 1.
    if 0 < s < 1:
        upper = int(k)*Fraction(log(s)) + Fraction(s/(1-s)**2)
        tail = exp(max(log(float_info.min), min(0., upper)))
    return r/(1-r)**3, r*(1+r)/(1-r)**5, tail


def simulate_exchange(n, m, p, q, *, duration, seed, burn_in=0.):
    """Gillespie time averages of E, its variance and occupancies from 0...01...1."""
    n, m = _sector(n, m)
    p, q, duration, burn_in = map(float, (p, q, duration, burn_in))
    if not (0 < q <= p and duration > 0 and burn_in >= 0 and
            all(isfinite(x) for x in (p, q, duration, burn_in))):
        raise ValueError("finite 0 < q <= p, positive duration and nonnegative burn-in required")
    state = [0]*(n-m) + [1]*m
    if m in (0, n):
        return 0., 0., state
    rng = Random(seed)
    t = -burn_in
    energy = 0
    first = second = 0.
    occupied = [0.] * n
    while t < duration:
        moves = []
        total = 0.
        for i, (left, right) in enumerate(zip(state, state[1:])):
            if left != right:
                total += p if left else q
                moves.append((total, i))
        end = min(duration, t + rng.expovariate(total))
        if end == t:
            raise ValueError("rates and time horizon exceed clock resolution")
        dt = end - max(0., t)
        if dt > 0:
            first += dt * energy
            second += dt * energy**2
            for i, bit in enumerate(state):
                occupied[i] += dt * bit
        t = end
        if t < duration:
            pick = rng.random() * total
            for threshold, i in moves:
                if pick < threshold:
                    break
            energy += -1 if state[i] else 1
            state[i], state[i+1] = state[i+1], state[i]
    mean = first/duration
    return mean, second/duration - mean**2, [v/duration for v in occupied]


def boundary_experiment():
    """Size sweep and an independent finite-time check of conservative exchange."""
    r, k = Fraction(1, 4), 8
    rows = []
    for n in (8, 16, 32, 64):
        m = n//2
        _, wall_var, _ = wall_law(n)
        z, mean, var, density = exchange_law(n, m, r)
        _, flat_mean, flat_var, _ = exchange_law(n, m, 1)
        rows.append({"n": n, "m": m, "wall_variance": float(wall_var),
                     "partition": float(z), "mean_E": float(mean), "variance_E": float(var),
                     "density": list(map(float, density)),
                     "unbiased_mean_E": float(flat_mean), "unbiased_variance_E": float(flat_var)})
    bound_mean, bound_var, tail = exchange_bounds(r, k)
    params = dict(n=16, m=8, p=1., q=float(r), duration=80000., burn_in=256., seed=613)
    mean, var, density = simulate_exchange(**params)
    return {"r": float(r), "sweep": rows, "mean_E_bound": float(bound_mean),
            "variance_E_bound": float(bound_var), "tail_threshold": k, "tail_bound": tail,
            "gillespie": {**params, "mean_E": mean, "variance_E": var, "density": density}}


def tasep_density(n, alpha):
    """Exact finite open TASEP means for equal entry and exit below 1/2."""
    n, _ = _sector(n, 0)
    alpha = _ratio(alpha)
    if alpha >= Fraction(1, 2):
        raise ValueError("the coexistence example requires 0 < alpha < 1/2")
    a = 1/alpha
    # H = 1/(1-a*x), x = z/(1-x). Coefficients of x are Catalan numbers.
    catalan = [comb(2*i, i)//(i+1) for i in range(n)]
    h = [Fraction(1)]
    for k in range(n):
        h.append(a*sum(catalan[i]*h[k-i] for i in range(k+1)))

    def z(k):
        return sum(h[i]*h[k-i] for i in range(k+1))

    norm = z(n)
    means = [1 - a*z(n-1)/norm]
    # Z(a,1) has series (H-1)/(a*z), so no further convolution is needed.
    for i in range(1, n):
        means.append(means[-1] + (1-2*alpha)*h[i]*h[n-i]/norm)
    return means


def _prediction_experiment():
    slow, fast, diffusivity = .25, 2., .25
    rows = []
    for n in (16, 256, 4096):
        for lag in (1., 4., 8.):
            rows.append({"n": n, "lag": lag,
                         "single": block_prediction(n, 1, slow, fast, lag),
                         "quarter": block_prediction(n, n//4, slow, fast, lag),
                         "path_site_1": path_prediction(n, 1, slow, diffusivity, lag)})
    return {"slow": slow, "fast": fast, "diffusivity": diffusivity, "sweep": rows}


def _repair_experiment():
    h, j, mu = 7/171, 800/171, 1.
    roots, barrier = scar_barrier(h, j, mu)
    sizes = []
    for n in (20, 100, 400, 1600, 20000):
        potential = landscape(n, h, j, mu)
        start, target = 7*n//10, n//20
        log_time = log_escape_time(n, start, target, h, j, mu)
        sizes.append({"n": n, "start": start, "target": target,
                      "discrete_barrier": potential[n//4] - potential[start],
                      "log_mfpt": log_time, "log_mfpt_per_cell": log_time/n})
    return {"h": h, "j": j, "mu": mu, "roots": roots, "barrier": barrier, "sweep": sizes,
            "post_injury": [{"j": gain, "roots": post_injury_roots(gain, mu)}
                            for gain in (3., 4., 8.)]}


def _feedback_experiment():
    times = np.linspace(0, 180, 1801)
    runs = {}
    for label, h, j, mu, b, tau, initial in (
        ("pulse", 0., 8., 1., 4., 32., [.3, 0.]),
        ("scar", 0., 8., 1., .5, 32., [.3, 0.]),
        ("damped", 6/5, 27., 33/5, 9/5, 2/3, [.4, .6]),
        ("flare", 6/5, 27., 33/5, 9/5, 1., [.4, .6]),
    ):
        m, w = feedback_trajectory(h, j, mu, b, tau, initial, times)
        late = m[times >= 130]
        runs[label] = {"h": h, "j": j, "mu": mu, "b": b, "tau": tau, "initial": initial,
                       "peak_m": float(m.max()), "peak_time": times[m.argmax()],
                       "late_mean_m": float(late.mean()), "late_range_m": float(np.ptp(late)),
                       "end_w": w[-1]}
        if label == "flare":
            crossings = np.flatnonzero((late[:-1] < 1/3) & (late[1:] >= 1/3))
            runs[label]["mean_period"] = float(np.diff(crossings).mean()*.1)
    return {"hopf_tau": 5/6, "step": .1, "end": 180, "late_start": 130, "runs": runs}


def experiment() -> dict:
    """Stationary information, log escape times, inhibitor pulses and sorted interfaces."""
    boundary = boundary_experiment()
    alpha = Fraction(1, 4)
    boundary["tasep"] = {"alpha": float(alpha), "n": 64,
                         "density": list(map(float, tasep_density(64, alpha)))}
    return {"intervention": intervention_example(), "prediction": _prediction_experiment(),
            "repair": _repair_experiment(), "feedback": _feedback_experiment(),
            "boundary": boundary}
