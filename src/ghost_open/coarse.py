#!/usr/bin/env python3
"""Scalar Gaussian sensing with three explicit information budgets (note 02).

Precision functions return prior variance divided by posterior variance.
Rates are mutual informations in bits per sample, never packet lengths.
"""

from decimal import Decimal, localcontext
from math import exp, expm1, isfinite, log, log1p, sqrt
from typing import Literal

import numpy as np
from scipy.optimize import brentq

Architecture = Literal["distributed", "pooled"]
LOG4 = log(4)


def _budget(k: int, bits: float, snr: float) -> float:
    if k < 1 or int(k) != k:
        raise ValueError("k must be a positive integer")
    if bits < 0 or snr < 0 or not isfinite(bits + snr):
        raise ValueError("finite nonnegative bits and snr required")
    return LOG4 * bits


def distributed(k: int, bits: float, snr: float) -> float:
    """Equal marginal rates with independent additive Gaussian channels."""
    z = _budget(k, bits, snr) / k
    return 1 + k * snr * (-expm1(-z)) / (1 + snr * exp(-z))


def pooled(k: int, bits: float, snr: float) -> float:
    """Average the k observations before applying a single channel."""
    c = _budget(k, bits, snr)
    return (1 + k * snr) / (1 + k * snr * exp(-c))


def joint_budget(k: int, bits: float, snr: float) -> float:
    """Joint-information accounting for independent Gaussian test channels."""
    c = _budget(k, bits, snr)
    if c == 0 or snr == 0:
        return 1.0

    def excess(u):
        return k * u + log1p(k * snr * (-expm1(-u))) - c

    u = brentq(excess, 0, c / k, xtol=1e-30)
    return 1 + k * snr * (-expm1(-u))


def optimal_count(bits: float, snr: float) -> int | None:
    """Smallest maximizing integer under marginal rates, or None at infinity."""
    _budget(1, bits, snr)
    if bits == 0 or snr == 0:
        return 1
    if snr <= 1:
        return None
    # Binary search the first nonpositive forward difference. Near r = 1
    # adjacent precisions can agree to many more than 16 decimal places.
    with localcontext() as ctx:
        ctx.prec = 72
        rate, r = Decimal(float(bits)), Decimal(float(snr))

        def rising(n):
            a = Decimal(4) ** (-rate / n)
            b = Decimal(4) ** (-rate / (n + 1))
            return (n + 1) * (1 - b) * (1 + r*a) > n * (1 - a) * (1 + r*b)

        lo, hi = 0, 1
        while rising(hi):
            lo, hi = hi, 2*hi
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if rising(mid):
                lo = mid
            else:
                hi = mid
        return hi


def threshold(k: int, growth: float, architecture: Architecture) -> float:
    """Infimum bits per step for bounded second moment (strict threshold)."""
    _budget(k, 0, 0)
    if not isfinite(growth) or growth <= 1:
        raise ValueError("growth must be finite and greater than one")
    if architecture == "pooled":
        return 2 * log(growth) / LOG4
    if architecture == "distributed":
        return k * log1p((growth**2 - 1) / k) / LOG4
    raise ValueError("unknown architecture")


def feedback(k: int, bits: float, growth: float, architecture: Architecture,
             steps: int, *, process: float = 1.0, private: float = 1.0,
             initial: float = 1.0, samples: int = 0, seed: int = 25):
    """Prior variances and optional ensemble second moments after feedback.

    Implements a zero conditional mean at each prediction. Simulate the
    sufficient scalar statistic after averaging independent channel noises.
    """
    threshold(k, growth, architecture)
    _budget(k, bits, 0)
    if min(initial, process, private) <= 0 or steps < 0 or samples < 0:
        raise ValueError("positive variances and nonnegative counts required")
    pooled_first = architecture == "pooled"
    precision = pooled if pooled_first else distributed
    pred = np.empty(steps + 1)
    pred[0] = initial
    empirical = None
    if samples:
        rng = np.random.default_rng(seed)
        state = rng.normal(scale=sqrt(initial), size=samples)
        empirical = np.empty_like(pred)
        empirical[0] = np.mean(state**2)
    for i in range(steps):
        p = pred[i]
        ratio = precision(k, bits, p / private)
        pred[i + 1] = growth**2 * p / ratio + process
        if samples:
            if bits:
                # Variance of the noise on the decoded average.
                zeta = LOG4 * bits / (1 if pooled_first else k)
                source = (p + private/k) if pooled_first else (p + private)/k
                effective = private/k + source * exp(-zeta) / (-expm1(-zeta))
                z = state + rng.normal(scale=sqrt(effective), size=samples)
                state -= (p / (p + effective)) * z
            state = growth * state + rng.normal(scale=sqrt(process), size=samples)
            empirical[i + 1] = np.mean(state**2)
    return pred, empirical


def experiment() -> dict:
    """A fixed-budget sweep and an unstable sampled mode."""
    counts = [1, 2, 3, 4, 8, 32, 1024]
    bits, snr = 4.0, 5.0
    static = {"bits": bits, "snr": snr, "counts": counts,
              "optimal_count": optimal_count(bits, snr)}
    for fn in (distributed, pooled, joint_budget):
        static[fn.__name__] = [fn(k, bits, snr) for k in counts]
    k, bits, growth, steps = 8, 1.25, 2.0, 32
    control = {"k": k, "bits": bits, "growth": growth, "steps": steps,
               "samples": 30000, "seed": 25}
    for name in ("distributed", "pooled"):
        pred, empirical = feedback(k, bits, growth, name, steps, samples=30000)
        control[name] = {"critical_bits": threshold(k, growth, name),
                         "variance": pred[-1], "empirical": empirical[-1]}
    return {"relative_precision": static, "feedback": control}
