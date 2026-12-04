"""Complete the last two half-unit quaternion rows at odd width.

Each quaternion is stored as four signs giving twice its coordinates.
"""

from itertools import product

import numpy as np

from theory.code.quaternion_bridge_exact import hamilton


_CONJUGATE = np.array([1, -1, -1, -1])
_FIRST_ENTRIES = ((1, 1, 1, 1), (1, -1, -1, -1))


def _multiply(left, right):
    return np.stack(hamilton(np.moveaxis(left, -1, 0), np.moveaxis(right, -1, 0)), axis=-1)


def complete_two_rows(prefix):
    """Return a completed array, or None when its column parity forbids completion."""
    prefix = np.asarray(prefix)
    if prefix.ndim != 3 or prefix.shape[2] != 4:
        raise ValueError("store each quaternion as its four doubled coordinates")
    r, m, _ = prefix.shape
    if m < 3 or m % 2 == 0 or r != m - 2:
        raise ValueError("expected m-2 rows at odd width m >= 3")
    if not np.all((prefix == 1) | (prefix == -1)):
        raise ValueError("doubled half-unit coordinates must be signs")
    prefix = prefix.astype(np.int64, copy=False)
    for i in range(1, r):
        if _multiply(prefix[i], prefix[:i] * _CONJUGATE).sum(axis=1).any():
            raise ValueError("the prescribed quaternion rows must be orthogonal")
    parities = (prefix < 0).sum(axis=(0, 2)) % 2
    if np.all(parities == parities[0]):
        return None

    # J = 4(mI - B*B). Two rows of J suffice for interpolation.
    def residual_row(index):
        row = -_multiply(prefix[:, index:index+1] * _CONJUGATE, prefix).sum(axis=0)
        row[index, 0] += 4 * m
        return row

    first = residual_row(0)
    norms = (first * first).sum(axis=1)
    pivot = int(np.flatnonzero(norms < 64)[0])
    second = residual_row(pivot)
    off_diagonal = first[pivot]
    determinant = 64 - int(norms[pivot])

    # The eight left basis units have two orbits on the 16 first entries.
    for u in _FIRST_ENTRIES:
        u = np.array(u)
        for v in product((-1, 1), repeat=4):
            v = np.array(v)
            left = 8 * u - _multiply(v, off_diagonal * _CONJUGATE)
            right = 8 * v - _multiply(u, off_diagonal)
            trial = _multiply(left, first) + _multiply(right, second)
            if not np.all(np.abs(trial) == determinant):
                continue
            row = trial // determinant
            last_projection = first - _multiply(row[0] * _CONJUGATE, row)
            for initial in _FIRST_ENTRIES:
                last = _multiply(np.array(initial), last_projection)
                if np.all(np.abs(last) == 4):
                    return np.concatenate((prefix, row[None], (last // 4)[None]))
    raise ArithmeticError("the positive parity test disagrees with exact interpolation")
