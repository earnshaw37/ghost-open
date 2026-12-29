"""Shared matrix checks for stationary Gaussian and Markov models."""

import numpy as np


def real_array(value, name):
    value = np.asarray(value)
    if value.dtype.kind not in "iuf" or not np.isfinite(value).all():
        raise ValueError(f"{name} requires finite real entries")
    return value.astype(float, copy=False)


def _square(value, name):
    matrix = real_array(value, name)
    if matrix.ndim != 2 or not matrix.size or matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"{name} must be a nonempty square matrix")
    return matrix


def stable_drift(a):
    a = _square(a, "drift")
    poles = np.linalg.eigvals(a)
    if not np.all(poles.real < 0):
        raise ValueError("strictly stable drift required")
    return a, poles


def covariance_matrix(cov, *, shape=None, semidefinite=False):
    cov = _square(cov, "covariance")
    if shape is not None and cov.shape != shape:
        raise ValueError("covariance and drift must have matching shapes")
    # Test numerical rank in correlation units so small variances are allowed.
    variance = cov.diagonal()
    if np.any(variance < 0) or np.any(cov[variance == 0] != 0):
        raise ValueError("variances must be nonnegative and zero-variance rows must vanish")
    scale = np.sqrt(np.where(variance > 0, variance, 1.0))
    scaled = cov / scale[:, None] / scale[None, :]
    if np.max(abs(scaled - scaled.T)) > 1e-12:
        raise ValueError("covariance must be symmetric")
    eigenvalues = np.linalg.eigvalsh(scaled)
    # A zero eigenvalue can round in either direction.
    tol = len(cov) * np.finfo(float).eps * eigenvalues[-1]
    if semidefinite:
        if eigenvalues[0] < -tol:
            raise ValueError("noise covariance must be positive semidefinite")
    elif eigenvalues[0] <= tol:
        raise ValueError("covariance must be positive definite")
    return cov


def generator_matrix(q, *, column=False):
    convention = "column" if column else "row"
    q = _square(q, f"{convention} generator")
    rates = q.copy()
    np.fill_diagonal(rates, 0)
    # Compare each exit rate on its own scale, even for very slow chains.
    exits = rates.sum(axis=0 if column else 1)
    if np.any(rates < 0) or not np.allclose(exits, -q.diagonal(), rtol=1e-10, atol=0):
        raise ValueError(f"{convention} generator requires nonnegative off-diagonal "
                         f"rates and zero {convention} sums")
    return q
