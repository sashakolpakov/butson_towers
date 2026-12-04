"""Recover locally changed Hadamard matrices from their sign entries."""

from operator import index

import numpy as np
from sympy import Matrix


def _sign_matrix(matrix):
    raw = np.asarray(matrix) if isinstance(matrix, np.ndarray) else np.asarray(matrix, dtype=object)
    if raw.ndim != 2 or raw.shape[0] != raw.shape[1] or not raw.shape[0]:
        raise ValueError("expected a nonempty square matrix")
    if raw.dtype == object:
        if any(isinstance(x, (bool, np.bool_)) for x in raw.flat):
            raise ValueError("expected integer signs")
        try:
            values = [index(x) for x in raw.flat]
        except TypeError as exc:
            raise ValueError("expected integer signs") from exc
        if any(x not in (-1, 1) for x in values):
            raise ValueError("expected integer signs")
        return np.asarray(values, dtype=np.int64).reshape(raw.shape)
    if not np.issubdtype(raw.dtype, np.integer) or np.any((raw != 1) & (raw != -1)):
        raise ValueError("expected integer signs")
    return raw.astype(np.int64, copy=False)


def _anchor_certificate(clean, projected, signs):
    """Certify the rounded rows from a small Gram block and odd integrality."""
    a, n = signs.shape
    _, pivots = Matrix(projected).rref()
    if len(pivots) != a:
        return False
    anchors = list(pivots)
    block = signs[:, anchors]
    # These are the anchor rows of n times the perpendicular projection.
    kernel = -(clean[:, anchors].T @ clean)
    kernel[np.arange(a), anchors] += n
    if not np.array_equal(block.T @ block, kernel[:, anchors]):
        return False
    inverse = Matrix(block).inv()
    coefficients = Matrix(projected[:, anchors]) * inverse
    for i in range(a):
        if coefficients[i, i] <= sum(abs(coefficients[i, j]) for j in range(a) if i != j):
            return False
    reconstructed = inverse.T * Matrix(kernel)
    return all(x.is_Integer and x % 2 == 1 for x in reconstructed)


def _repair_rows(matrix, anchor_certificate):
    n = len(matrix)
    defect = matrix @ matrix.T
    np.fill_diagonal(defect, 0)
    degrees = np.count_nonzero(defect, axis=1)
    if not np.any(degrees):
        return matrix.copy()

    # If a rows changed and 2*a*s<n, exactly a degrees exceed a.
    # The left side is decreasing in a, so there is at most one solution.
    greater = n - np.cumsum(np.bincount(degrees, minlength=n))
    sizes = np.flatnonzero(greater == np.arange(n))
    if not len(sizes):
        return None
    touched = degrees > sizes[0]
    if np.any(defect[np.ix_(~touched, ~touched)]):
        return None
    clean = matrix[~touched]
    projected = n * matrix[touched] - defect[np.ix_(touched, ~touched)] @ clean
    if np.any(projected == 0):
        return None
    signs = np.sign(projected)
    if anchor_certificate:
        if not _anchor_certificate(clean, projected, signs):
            return None
    elif (np.any(signs @ clean.T) or
          not np.array_equal(signs @ signs.T, n * np.eye(len(signs), dtype=np.int64))):
        return None
    result = matrix.copy()
    result[touched] = signs
    return result


def repair_sign_matrix(matrix, *, anchor_certificate=False):
    """Return an exact Hadamard repair, or None when the criterion is inconclusive.

    Recovery is guaranteed when a rows have changed with at most s flips in
    any of them and 2*a*s is less than the order. The same guarantee holds
    after transposition. The input is preserved. By default the new signs
    are verified against their peers. With ``anchor_certificate=True`` an
    exact rational certificate from the known perpendicular space is used.
    Both methods give the guarantee above. Their outcomes may differ outside
    it. Passing a Hadamard matrix returns a copy.
    """
    matrix = _sign_matrix(matrix)
    result = _repair_rows(matrix, anchor_certificate)
    if result is not None:
        return result
    result = _repair_rows(matrix.T, anchor_certificate)
    return None if result is None else result.T


def _peel_rows(original, *, half_distance):
    order = len(original)
    decoded = np.empty_like(original)
    remaining = np.arange(order)
    projected = order * original
    changes = 0
    group_start = order
    group_rounds = 0

    while remaining.size:
        candidates = np.where(projected < 0, -1, 1)
        residuals = candidates @ original.T
        residuals[np.arange(remaining.size), remaining] -= order
        accepted = np.abs(residuals).sum(axis=1) < order
        if not np.any(accepted):
            return None

        new_labels = remaining[accepted]
        new_rows = candidates[accepted]
        decoded[new_labels] = new_rows
        if half_distance:
            changes += np.count_nonzero(new_rows != original[new_labels])
            if 2 * changes >= order:
                return None

        remaining = remaining[~accepted]
        if not remaining.size:
            break

        if half_distance:
            # The Hamming bound gives fourfold shrinkage every three rounds.
            # The infinity-to-one bound allows slower recovery.
            group_rounds += 1
            if group_rounds == 3:
                if 4 * remaining.size > group_start:
                    return None
                group_start = remaining.size
                group_rounds = 0

        # Keep the original rows projected off all accepted sign rows,
        # with the projection scaled by n to retain exact integers.
        projected = projected[~accepted] - (original[remaining] @ new_rows.T) @ new_rows

    if not np.array_equal(decoded @ decoded.T, order * np.eye(order, dtype=np.int64)):
        return None
    return decoded


def decode_hadamard_half_distance(matrix):
    """Recover the unique Hadamard matrix differing in fewer than n/2 entries.

    Return None if the open Hamming ball contains no Hadamard matrix.
    The sign input is preserved. The decoder takes O(n^3) arithmetic
    operations and O(n^2) storage. See theory/proofs/hadamard_decoding_radius.md.
    """
    return _peel_rows(_sign_matrix(matrix), half_distance=True)


def decode_hadamard_infinity_to_one(matrix):
    """Recover H if the sign input X satisfies ||X-H||_(infinity to one) < n.

    The norm is the maximum of ||(X-H)z||_1 over all sign words z. Every
    returned square passes the exact Hadamard Gram identity. Outside the
    guaranteed region the algorithm may return a verified square or None.
    It preserves the input and takes O(n^4) arithmetic operations in the
    worst case and O(n^2) storage. See theory/proofs/inverse_decoder_neighbourhoods.md.
    """
    return _peel_rows(_sign_matrix(matrix), half_distance=False)
