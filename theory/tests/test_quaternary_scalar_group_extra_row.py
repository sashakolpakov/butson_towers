import numpy as np

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.tests.test_quaternary_scalar_group_frames import (
    H2, I2, K, design, monomial, pairs, realify,
)


def paired_bulk_at_width_212():
    u0, v0, w0 = design((6, 1, 1))[0]
    pairing = design((6, 1, 1))[1]
    step = np.array([[1, -1], [-1, -1]])
    u = np.kron(w0, K) + np.kron(u0, step)
    v = np.kron(v0, step)
    w = np.kron(w0, I2)
    eye = np.eye(4, dtype=int)
    conf = np.array([[0, 1, 1, 1], [-1, 0, -1, 1],
                     [-1, 1, 0, -1], [-1, -1, 1, 0]])
    spatial = (eye + conf) @ monomial([-1, 2, 4, 3])
    group_matrix = np.kron(-u + 3*v, spatial) + np.kron(w, eye + 3*conf)
    group_pairing = np.kron(np.kron(pairing, I2), eye)
    core = np.kron(H2, H2)[1:, 1:]
    ones = np.ones_like(core)
    bulk = (np.kron(np.kron(u, spatial), core)
            + np.kron(np.kron(v, spatial), ones)
            + np.kron(w, np.kron(eye, ones - 2*np.eye(3, dtype=int))
                      + np.kron(conf, ones)))
    return group_matrix, bulk, list(pairs(group_pairing))


def test_one_defect_at_quaternary_width_106():
    """Append a row after assigning all ten quaternary donor rows."""
    group_matrix, bulk, group_pairs = paired_bulk_at_width_212()
    word = np.array([[1, 1, 1, 1], [-1, -1, -1, -1],
                     [1, 1, 1, 1], [-1, -1, -1, -1],
                     [1, -1, -1, 1], [-1, -1, -1, -1],
                     [-1, -1, 1, 1], [1, 1, 1, 1]])
    y = (word[:, None, :] * np.array([1, -1])[:, None]).ravel()
    np.testing.assert_array_equal((group_matrix @ y)[[0, 16]], [20, 4])
    y[40] *= -1
    scores = group_matrix @ y
    ordinary = [pair for pair in group_pairs
                if all(abs(scores[index]) == 2 for index in pair[:2])]
    distinguished = next(pair for pair in group_pairs if pair[0] == 0)
    assert sorted(abs(scores[index]) for index in distinguished[:2]) == [2, 18]
    assert len(ordinary) == 11

    donor = realify(paley_quaternary_donor(19))
    layout = [distinguished, *ordinary[:9]]
    rotations = [np.linalg.matrix_power(K, power) for power in range(4)]
    i, j, sign = distinguished
    for column in range(donor.shape[1]):
        z = donor[0].copy()
        z[column] *= -1
        if any(np.array_equal(rot @ (donor[:2] @ z), -scores[[i, j]] * [1, sign])
               for rot in rotations):
            break
    else:
        raise AssertionError("no donor flip matched the distinguished score pair")

    raw = []
    for row, (i, j, sign) in enumerate(layout):
        twins = donor[2*row:2*row + 2]
        target = -scores[[i, j]] * [1, sign]
        twins = next(rot @ twins for rot in rotations
                     if np.array_equal(rot @ (twins @ z), target))
        for k in range(3):
            raw.extend([np.r_[bulk[3*i + k], twins[0]], np.r_[sign*bulk[3*j + k], twins[1]]])
    col_pairs = [(3*i + k, 3*j + k, sign) for i, j, sign in group_pairs for k in range(3)]
    col_pairs += [(192 + k, 193 + k, 1) for k in range(0, 20, 2)]
    first, second, orientation = np.array(col_pairs).T
    extra = np.r_[np.repeat(y, 3), z]
    partner = extra.copy()
    partner[first] = -orientation * extra[second]
    partner[second] = orientation * extra[first]
    raw = np.array([*raw, extra, partner])
    np.testing.assert_array_equal(raw @ raw.T, 212*np.eye(62, dtype=int))
    a, b = raw[::2, first], raw[1::2, first]
    np.testing.assert_array_equal(raw[::2, second]*orientation, -b)
    np.testing.assert_array_equal(raw[1::2, second]*orientation, a)
    real, imag = (a+b)//2, (b-a)//2
    assert real.shape == (31, 106)
    assert np.all(abs(real) + abs(imag) == 1)
    np.testing.assert_array_equal(real @ real.T + imag @ imag.T, 106*np.eye(31, dtype=int))
    assert not (imag @ real.T - real @ imag.T).any()
