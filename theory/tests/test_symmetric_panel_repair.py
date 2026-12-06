"""Exact checks for symmetric integer margins and the repaired Gram action."""

from itertools import product

import numpy as np

from theory.tests.test_symmetric_prescribed_corner import literal_paley, walsh_entry


def test_symmetric_block_totals_have_an_integral_correction():
    # Use 2L so all calculations, including the double projection, are integral.
    for d in range(2, 7):
        patterns = [(1, *tail) for tail in product((1, -1), repeat=d-1)]
        v = np.array(patterns).T
        twice_l = np.zeros((len(patterns), d), dtype=int)
        twice_l[0, 0] = 2
        for i in range(1, d):
            k = patterns.index(tuple(-1 if j == i else 1 for j in range(d)))
            twice_l[k, 0] = 1
            twice_l[k, i] = -1
            twice_l[0] -= twice_l[k]
        assert np.array_equal(v @ twice_l, 2*np.eye(d, dtype=int))
        random = np.random.default_rng(d)
        true = random.integers(0, 100, size=(len(patterns),)*2)
        true += true.T.copy()
        target = true @ v.T
        trial = random.integers(-20, 21, size=true.shape)
        trial += trial.T.copy()
        residual = target - trial @ v.T
        linear = residual @ twice_l.T
        correction = 2*(linear + linear.T) - twice_l @ v @ linear
        assert np.all(correction % 4 == 0)
        total = trial + correction//4
        assert np.array_equal(total @ v.T, target)
        assert np.array_equal(total, total.T)


def test_symmetric_sign_repair_of_actual_donor_directions():
    # Literal feasible sign solution to ZB=BW at a principal Walsh crop.
    corner = [0, 1, 2, 15]
    keep = [j for j in range(16) if j not in corner]
    donor = np.array([[walsh_entry(i, j) for j in range(16)] for i in range(16)])
    d = donor[np.ix_(corner, corner)]
    b = donor[np.ix_(keep, corner)]
    a = donor[np.ix_(keep, keep)]
    w = np.array([[2, 2, 2, 0], [2, 0, -2, -2], [2, -2, 0, 2], [0, -2, 2, -2]])
    rows = (0x9dc, 0x142, 0x9a1, 0x3c1, 0xf51, 0xc04,
            0x81b, 0x48d, 0x51f, 0x218, 0x5b0, 0x075)
    n = len(rows)
    z = np.array([[1 - 2*((mask >> j) & 1) for j in range(n)] for mask in rows])
    assert np.array_equal(a @ b, -b @ d)
    assert np.array_equal(a @ a @ b, 4*b)
    assert np.array_equal(b.T @ b, n*np.eye(4, dtype=int))
    assert np.array_equal(z, z.T) and z.trace() == 0
    assert np.array_equal(w, w.T) and w.trace() == 0
    assert np.array_equal(z @ b, b @ w)
    assert np.array_equal(z @ z @ b, n*b)
    defect = z @ z - n*np.eye(n, dtype=int)
    assert np.any(defect) and np.all(defect % 4 == 0)
    assert np.all(defect @ z % 8 == 0) and np.all(defect.sum(axis=1) == 0)

    orthogonal = literal_paley(11)
    e = z - orthogonal
    assert np.sum(defect**2) == 2*np.sum((defect @ z)*e) - np.sum(defect*(e @ e.T))
