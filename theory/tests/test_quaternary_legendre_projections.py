"""Exact reconstruction of the projected quaternary Legendre words."""

from math import gcd

import numpy as np
import pytest


# First coordinates differ, but each row of three norm-q vectors is in
# one residue class modulo 2L. Both parities of (q-1)/L occur.
CASES = [
    (3, 20743, [(-122, 3, 15, 75), (-50, 3, 3, 135), (22, 3, 45, 135)]),
    (4, 65545, [(-203, 156, 0, 0), (-75, 4, 48, 240), (53, 4, 112, 224)]),
    (4, 65549, [(-241, -6, -6, -86), (-209, -6, -94, 114), (-177, -6, 50, 178)]),
    (6, 331795, [(-548, -9, -9, -177), (-476, -21, 183, 267), (-404, 3, -153, -381)]),
    (12, 5308441, [(-1859, 828, 24, 1080), (-707, 804, 24, 2040), (445, 12, 144, 2256)]),
    (12, 5308453, [(-2213, 54, -162, -618), (-1925, 6, 6, -1266), (-1637, -18, 462, -1554)]),
]


def twelfth_roots():
    # Coordinates on 1,z,z²,z³ with z⁴=z²−1 and z³=i.
    powers = []
    root = (1, 0, 0, 0)
    for _ in range(12):
        powers.append(root)
        a, b, c, d = root
        root = (-d, a, b+d, c)
    assert root == powers[0]
    return np.array(powers, dtype=np.int64)


def gaussian_product(pair, scalar):
    x, y = scalar
    real, imag = pair[:, 0], pair[:, 1]
    return np.column_stack((x*real-y*imag, y*real+x*imag))


@pytest.mark.parametrize("length,q,points", CASES)
def test_independent_character_orbits_and_physical_margins(length, q, points):
    points = np.array(points, dtype=np.int64)
    assert np.all((points**2).sum(axis=1) == q)
    assert np.all((points-points[0]) % (2*length) == 0)
    fibre = (q-1) // length
    assert fibre*length == q-1 and (4*length)**4 <= q
    orbits = {}
    for a in range(length):
        common = gcd(a, length)
        order = length // common
        residue = (a // common) % 4 if order % 4 == 0 else 0
        orbits.setdefault((order, residue), []).append(a)

    powers = twelfth_roots()
    numerator = np.zeros((length, 2, 2), dtype=np.int64)
    profiles = {}
    for (order, residue), exponents in orbits.items():
        if order == 1:
            profile = np.array([[1, 1], [0, 0]])
        else:
            choice = {0: 2, 1: 0, 3: 1}[residue]
            profile = gaussian_product(points[choice].reshape(2, 2), (1, 1))
            assert (profile**2).sum() == 2*q
        profiles[order, residue] = profile
        for r in range(length):
            indices = [(12 // length)*a*r % 12 for a in exponents]
            real, z, zz, imag = powers[indices].sum(axis=0)
            assert z == zz == 0
            numerator[r] += gaussian_product(profile, (real, imag))
    if length % 4 == 0:
        assert not np.array_equal(profiles[4, 1], profiles[4, 3])
    assert not np.any(numerator % length)
    cells = numerator // length
    assert np.array_equal(cells.sum(axis=0), [[1, 1], [0, 0]])
    for t in range(length):
        shifted = np.roll(cells, -t, axis=0)
        real = (cells*shifted).sum()
        imag = (cells[:, :, 1]*shifted[:, :, 0]-cells[:, :, 0]*shifted[:, :, 1]).sum()
        assert real == 2*q*(t == 0)-2*fibre and imag == 0

    # A physical cell is filled with the required real and imaginary units,
    # then as many cancelling real pairs as its remaining space permits.
    for coordinate in range(2):
        counts = []
        for real, imag in cells[:, coordinate]:
            spare = fibre-abs(real)-abs(imag)
            assert spare >= 0 and spare % 2 == 0
            counts.append([max(real, 0)+spare//2, max(-real, 0)+spare//2,
                           max(imag, 0), max(-imag, 0)])
        counts = np.array(counts)
        units = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]])
        assert np.all(counts.sum(axis=1) == fibre)
        assert np.array_equal(counts @ units, cells[:, coordinate])
        if length == 4:
            word = np.empty((q-1, 2), dtype=np.int8)
            for r, multiplicities in enumerate(counts):
                word[r::length] = np.repeat(units, multiplicities, axis=0)
            assert np.all(abs(word).sum(axis=1) == 1)
            assert np.array_equal(word.reshape(fibre, length, 2).sum(axis=0),
                                  cells[:, coordinate])
