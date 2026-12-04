"""Exact replay of the square sign block construction with sparse Gram errors."""

from math import comb

import numpy as np

from .scarpis_extension import paley_core
from .spectral_rigidity import skew_conference


def _sign_array(values):
    array = np.asarray(values)
    if (array.ndim != 2 or not np.issubdtype(array.dtype, np.integer)
            or not np.all((array == 1) | (array == -1))):
        raise ValueError("expected a two-dimensional array of integer signs")
    return array.astype(np.int64, copy=False)


def sparse_gram_blocks(outer, skew, library):
    """Return the sign array, checking both ordinary Grams by block identities."""
    outer, skew, library = map(_sign_array, (outer, skew, library))
    s, k = len(outer), len(skew)
    d = library.shape[1]
    if not (s > 0 and k > 0 and s % 8 == k % 8 == 0 and d % 8 == 4):
        raise ValueError("s and k must be positive multiples of eight, d = 4 mod 8")
    if (outer.shape != (s, s) or not np.array_equal(outer, outer.T)
            or np.any(np.diag(outer) != 1) or np.any(outer.sum(axis=1))):
        raise ValueError("outer must be symmetric with unit diagonal and balanced rows")
    eye_k = np.eye(k, dtype=np.int64)
    if (skew.shape != (k, k) or not np.array_equal(skew + skew.T, 2 * eye_k)
            or not np.array_equal(skew @ skew.T, k * eye_k)):
        raise ValueError("skew must be a skew Hadamard matrix")
    if (library.shape[0] != k or np.any(library.sum(axis=1))
            or not np.array_equal(library @ library.T, d * eye_k)):
        raise ValueError("library must have k balanced, pairwise orthogonal rows")

    main = np.kron(outer, skew) - 2 * np.eye(s * k, dtype=np.int64)
    bridge = np.tile(library, (s, 1))
    corner = 2 * np.eye(d, dtype=np.int64) - 1
    matrix = np.block([[main, bridge], [bridge.T, corner]])
    top = np.kron(k * (outer @ outer) - 4 * outer + 4 * np.eye(s, dtype=np.int64) + d,
                  eye_k)
    bottom = s * (library.T @ library) + (d - 4) + 4 * np.eye(d, dtype=np.int64)
    zero = np.zeros((s * k, d), dtype=np.int64)
    expected = np.block([[top, zero], [zero.T, bottom]])
    for gram in (matrix @ matrix.T, matrix.T @ matrix):
        if not np.array_equal(gram, expected):
            raise ArithmeticError("the literal Gram disagrees with its block formula")
        off_diagonal = gram[np.triu_indices(len(matrix), 1)]
        if (np.any(off_diagonal % 8)
                or np.count_nonzero(off_diagonal) > k * comb(s, 2) + comb(d, 2)):
            raise ArithmeticError("the Gram congruence or support bound failed")
    return matrix


def paley_control():
    """Order 84 with s=k=8 and eight balanced rows of a Paley matrix of order 20."""
    k = 8
    balanced = np.repeat([1, -1], 4)
    outer = np.outer(balanced, balanced)
    skew = np.asarray(skew_conference(k).tolist(), dtype=np.int64) + np.eye(k, dtype=np.int64)
    core, _ = paley_core(19)
    library = np.column_stack((np.ones(k, dtype=np.int64), core[:k]))
    return sparse_gram_blocks(outer, skew, library)


if __name__ == "__main__":
    matrix = paley_control()
    n = len(matrix)
    for name, gram in (("rows", matrix @ matrix.T), ("columns", matrix.T @ matrix)):
        bad = np.count_nonzero(gram[np.triu_indices(n, 1)])
        print(f"Order {n}, {bad} nonorthogonal {name} pairs out of {comb(n, 2)}")
