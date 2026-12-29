"""Exact polynomial certificate for all positive one-way five-cycle rates (§4E)."""

from functools import lru_cache
from itertools import product
from math import comb

import numpy as np


def determinant(matrix):
    """Fraction-free elimination. Every entry and intermediate is a Python int."""
    a = matrix.tolist()
    n = len(a)
    previous = sign = 1
    for k in range(n-1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[pivot], a[k] = a[k], a[pivot]
            sign = -sign
        for i in range(k+1, n):
            for j in range(k+1, n):
                value = a[k][k]*a[i][j] - a[i][k]*a[k][j]
                a[i][j], remainder = divmod(value, previous)
                assert remainder == 0
        previous = a[k][k]
    return sign*a[-1][-1]


def sample(m):
    """Evaluate the 24 by 24 polynomial determinant, even at singular K."""
    eye = np.eye(5, dtype=object)
    lap = eye - np.roll(eye, -1, axis=0)
    b = eye[:, :4] - eye[:, 4:]
    u = np.vstack([b, 0*b])
    g = np.hstack([0*lap, lap])
    mass = np.diag(np.array(m, dtype=object))
    k = np.block([[lap, -mass], [mass, lap]])
    return determinant(np.block([
        [12*b.T @ b, 5*u.T, u.T],
        [u, k, 0*k],
        [5*u, -g.T @ g, k.T],
    ]))


def transform(tensor, axis, matrix):
    return np.moveaxis(np.tensordot(matrix, tensor, axes=(1, axis)), 0, axis)


def rotations(t):
    return (t[i:] + t[:i] for i in range(5))


def coefficients():
    # Each variable occurs in four rows. Interpolation is exact in each axis.
    p = np.empty((5,)*5, dtype=object)
    for index in np.ndindex(p.shape):
        first = min(rotations(index))
        p[index] = sample([i-2 for i in index]) if first == index else p[first]
    inverse = np.array([[0, 0, 24, 0, 0], [2, -16, 0, 16, -2],
                        [-1, 16, -30, 16, -1], [-2, 4, 0, -4, 2],
                        [1, -4, 6, -4, 1]], dtype=object)
    assert np.array_equal(inverse @ np.vander(range(-2, 3), increasing=True), 24*np.eye(5))
    for i in range(5):
        p = transform(p, i, inverse)
    assert not np.any(p % 24**5)
    return p // 24**5


@lru_cache(None)
def box_matrix(a, b):
    # Column i gives coefficients of 16^(4-i) (a + b t)^i (1 + t)^(4-i).
    return np.array([
        [16**(4-i)*sum(comb(i, k)*comb(4-i, j-k)*a**(i-k)*b**k
                       for k in range(min(i, j)+1)) for i in range(5)]
        for j in range(5)], dtype=object)


def certify(raw, corner, lo=(0,)*5, hi=(16,)*5, depth=0):
    """Cover (lo/16, hi/16] by boxes with positive polynomial certificates."""
    p = raw.copy()
    if corner and not any(lo):
        # Subtract the nonnegative form proved in GhostOpen.Five.cornerSOS.
        a = [[97, -42, 62, -21, -63], [-42, 71, -42, 0, 0],
             [62, -42, 97, -56, -28], [-21, 0, -56, 47, 12], [-63, 0, -28, 12, 71]]
        for i, j in product(range(5), repeat=2):
            index = tuple((k == i) + (k == j) for k in range(5))
            p[index] -= 168*a[i][j]
    for i in range(5):
        p = transform(p, i, box_matrix(lo[i], hi[i]))
    if p.min() >= 0 and p[(4,)*5] > 0:
        return 1
    assert depth < 20, (lo, hi, p.min())
    axis = depth % 5
    mid = ((lo[axis] + hi[axis]) // 2,)
    left = hi[:axis] + mid + hi[axis+1:]
    right = lo[:axis] + mid + lo[axis+1:]
    return (certify(raw, corner, lo, left, depth+1)
            + certify(raw, corner, right, hi, depth+1))


def test_positive_determinant():
    p = coefficients()
    counts = []
    for mask in product(range(2), repeat=5):
        if mask != max(rotations(mask)):
            continue
        # For m_i > 1 substitute 1/q_i and clear q_i^4.
        raw = np.flip(p, axis=tuple(i for i in range(5) if mask[i]))
        counts.append(certify(raw, mask == (1, 0, 1, 0, 0)))
    assert counts == [1, 6, 84, 1, 10, 1, 1, 1]


def test_mixed_cycle_sector():
    """Real form of the grounded Hermitian test in the general five-state bound."""
    from itertools import permutations

    def lap(c):
        a = np.zeros((5, 5), dtype=object)
        for i, j in zip(c, c[1:] + c[:1]):
            a[i, i], a[i, j] = 1, -1
        return a[:4, :4]

    base = tuple(range(5))
    minors = []
    for length in range(2, 6):
        for c in permutations(base, length):
            if c[0] != min(c) or c == base:
                continue
            g = 54*lap(base) + lap(c)
            d, j = 41*(g+g.T), 30*(g-g.T)
            h = np.block([[d, -j], [j, d]])
            minors.append([determinant(h[:k, :k]) for k in range(1, 9)])
    assert len(minors) == 83
    assert all(min(column) > 0 for column in zip(*minors))
