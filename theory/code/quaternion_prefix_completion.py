"""Complete the last two or three half-unit quaternion rows at odd width.

Each quaternion is stored as four signs giving twice its coordinates.
"""

from itertools import product

import numpy as np

from theory.code.quaternion_bridge_exact import hamilton


_CONJUGATE = np.array([1, -1, -1, -1])
_FIRST_ENTRIES = ((1, 1, 1, 1), (1, -1, -1, -1))


def _multiply(left, right):
    return np.stack(hamilton(np.moveaxis(left, -1, 0), np.moveaxis(right, -1, 0)), axis=-1)


def _validated_prefix(prefix, missing, minimum_width):
    prefix = np.asarray(prefix)
    if prefix.ndim != 3 or prefix.shape[2] != 4:
        raise ValueError("store each quaternion as its four doubled coordinates")
    r, m, _ = prefix.shape
    if m < minimum_width or m % 2 == 0 or r != m - missing:
        raise ValueError(f"expected m-{missing} rows at odd width m >= {minimum_width}")
    if not np.all((prefix == 1) | (prefix == -1)):
        raise ValueError("doubled half-unit coordinates must be signs")
    prefix = prefix.astype(np.int64, copy=False)
    for i in range(1, r):
        if _multiply(prefix[i], prefix[:i] * _CONJUGATE).sum(axis=1).any():
            raise ValueError("the prescribed quaternion rows must be orthogonal")
    return prefix


def _residual_row(prefix, index):
    """One row of the integral matrix J = 4(mI - B*B)."""
    row = -_multiply(prefix[:, index:index+1] * _CONJUGATE, prefix).sum(axis=0)
    row[index, 0] += 4 * prefix.shape[1]
    return row


def complete_two_rows(prefix):
    """Return a completed array, or None when its column parity forbids completion."""
    prefix = _validated_prefix(prefix, 2, 3)
    parities = (prefix < 0).sum(axis=(0, 2)) % 2
    if np.all(parities == parities[0]):
        return None

    first = _residual_row(prefix, 0)
    norms = (first * first).sum(axis=1)
    pivot = int(np.flatnonzero(norms < 64)[0])
    second = _residual_row(prefix, pivot)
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


def _three_row_residue(prefix):
    """Choose one of the three possible rows in every complete binary basis."""
    bits = (prefix < 0).sum(axis=2) % 2
    flip = 1 ^ (int(bits[0].sum()) % 2)
    basis = bits ^ flip
    # P = I + basis.T @ basis over F2.  P(1) is the characteristic
    # vector of the 3-dimensional complement; it cannot be a basis row
    # because its perpendicular plane is alternating.
    characteristic = 1 ^ np.bitwise_xor.reduce(basis, axis=0)
    for j in range(basis.shape[1]):
        vector = np.bitwise_xor.reduce(basis[basis[:, j] == 1], axis=0, initial=0)
        vector[j] ^= 1
        if vector.any() and not np.array_equal(vector, characteristic):
            if int(vector.sum()) % 2 == 0:
                vector ^= characteristic
            return vector ^ flip
    raise ArithmeticError("the binary complement does not have dimension three")


def complete_three_rows(prefix):
    """Complete an odd-width prefix over the half-units, or return None.

    The three binary residue rows are forced up to permutation. Fix one
    and interpolate it at three quaternion-independent columns. After
    normalizing its first entry, at most 64 assignments remain.
    """
    prefix = _validated_prefix(prefix, 3, 5)
    colors = _three_row_residue(prefix)

    # Successive Schur complements, multiplied by their scalar pivots
    # to keep every coefficient integral. Only three rows are needed.
    first = _residual_row(prefix, 0)
    a = first[0, 0]
    second_diagonal = a*a - (first * first).sum(axis=1)
    j = int(np.flatnonzero(second_diagonal > 0)[0])
    second = a * _residual_row(prefix, j) - _multiply(first[j] * _CONJUGATE, first)
    b = second_diagonal[j]
    third_diagonal = b * second_diagonal - (second * second).sum(axis=1)
    k = int(np.flatnonzero(third_diagonal > 0)[0])
    reduced_k = a * _residual_row(prefix, k) - _multiply(first[k] * _CONJUGATE, first)
    third = b * reduced_k - _multiply(second[k] * _CONJUGATE, second)
    c = third_diagonal[k]

    # Each step adds a complement row vanishing at all earlier pivots.
    # The eight signed basis units act transitively on either first colour.
    units = np.array(list(product((-1, 1), repeat=4)))
    parity = (units < 0).sum(axis=1) % 2
    one = _multiply(np.array(_FIRST_ENTRIES[colors[0]]), first)
    denominator = a*b*c
    for v in units[parity == colors[j]]:
        two = b * one + _multiply(a*v - one[j], second)
        for w in units[parity == colors[k]]:
            trial = c * two + _multiply(a*b*w - two[k], third)
            if not np.all(np.abs(trial) == denominator):
                continue
            row = trial // denominator
            if not np.array_equal((row < 0).sum(axis=1) % 2, colors):
                continue
            if _multiply(prefix, row * _CONJUGATE).sum(axis=1).any():
                raise ArithmeticError("the interpolated row is not perpendicular to the prefix")
            return complete_two_rows(np.concatenate((prefix, row[None])))
    return None
