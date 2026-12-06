"""Exact Hadamard completion of a sign corner missing at most seven lines per axis."""

from itertools import product
from operator import index

import numpy as np
from sympy import Matrix

from .odd_pivot_completion import _sign_matrix


def _factor_distinct(gram, columns):
    """Search on one representative per parallel row line."""
    pivots = list(gram.rref()[1])
    if not pivots or len(pivots) > columns:
        return None
    metric = gram.extract(pivots, pivots)
    if not metric.is_positive_definite:
        return None
    inverse = metric.inv()
    interpolation = gram[:, pivots] * inverse
    # A column of a factor lies in the range of the Gram. Its entries
    # on the pivots fix it, and its whole sign can be chosen freely.
    for tail in product((1, -1), repeat=len(pivots) - 1):
        values = Matrix((1, *tail))
        norm = (values.T * inverse * values)[0]
        if norm > 1 or (len(pivots) == columns and norm != 1):
            continue
        word = interpolation * values
        if any(entry not in (-1, 1) for entry in word):
            continue
        if columns == 1:
            if word * word.T == gram:
                return word
            continue
        rest = _factor_distinct(gram - word * word.T, columns - 1)
        if rest is not None:
            return word.row_join(rest)
    return None


def _factor(gram, columns):
    """Factor an integral Gram, restoring parallel rows after the search."""
    size = len(gram)
    if columns == 0:
        return None if gram.any() else np.empty((size, 0), dtype=np.int64)
    if (np.any(gram.diagonal() != columns) or np.any(np.abs(gram) > columns)
            or np.any((gram - columns) % 2)):
        return None

    # Equality in Cauchy–Schwarz fixes the relative signs. Validate the
    # entire Gram relation before deleting duplicates, including on inputs
    # for which a positive semidefinite factor might not exist.
    representatives = []
    classes = np.full(size, -1, dtype=np.intp)
    signs = np.empty(size, dtype=np.int64)
    for i in range(size):
        if classes[i] >= 0:
            continue
        if len(representatives) == 2 ** (columns - 1):
            return None
        group = np.flatnonzero(np.abs(gram[i]) == columns)
        relative = gram[i, group] // columns
        if not np.array_equal(gram[group, :], relative[:, None] * gram[i]):
            return None
        classes[group] = len(representatives)
        signs[group] = relative
        representatives.append(i)

    reduced = gram[np.ix_(representatives, representatives)]
    factor = _factor_distinct(Matrix(reduced.tolist()), columns)
    if factor is None:
        return None
    return np.asarray(factor.tolist(), dtype=np.int64)[classes] * signs[:, None]


def _deficit(signs, order):
    # Each scalar product is a sum of at most order integer signs.
    gram = -(signs @ signs.T)
    gram[np.diag_indices_from(gram)] += order
    return gram


def complete_sign_core(rows, order):
    """Preserve the supplied corner, returning a full sign matrix or None.

    The order must be divisible by four. Both core dimensions must be
    positive, with zero to seven rows and zero to seven columns missing.
    Invalid inputs raise ValueError. All Gram and pivot tests are exact.
    """
    try:
        n = index(order)
    except TypeError as exc:
        raise ValueError("expected an integer order") from exc
    if isinstance(rows, np.ndarray) and rows.ndim == 2 and rows.dtype.kind in "iu":
        if not np.all((rows == 1) | (rows == -1)):
            raise ValueError("expected exact integer signs")
        core = np.asarray(rows, dtype=np.int64)
    else:
        core = np.asarray(_sign_matrix(rows), dtype=np.int64)
    height, width = core.shape
    if n < 4 or n % 4 or min(height, width) < 1 or not (
        0 <= n - height <= 7 and 0 <= n - width <= 7
    ):
        raise ValueError("expected a nonempty sign corner missing up to seven lines per axis")
    transposed = height > width
    if transposed:
        core = core.T
    right = _factor(_deficit(core, n), n - core.shape[1])
    if right is None:
        return None
    prefix = np.column_stack((core, right))
    bottom = _factor(_deficit(prefix.T, n), n - prefix.shape[0])
    if bottom is None:
        raise ArithmeticError("the completed prefix did not pass seven-row completion")
    result = np.vstack((prefix, bottom.T))
    if _deficit(result, n).any():
        raise ArithmeticError("completed square failed the exact Gram check")
    return Matrix((result.T if transposed else result).tolist())
