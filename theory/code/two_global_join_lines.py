"""Complete four sign rectangles for a chosen native row and column."""

from dataclasses import dataclass, replace

import numpy as np

from .multiscale_anchors import _fill_block
from .partial_sign_absorber import _integer
from .two_axis_score_extension import TwoAxisWitness, _orthogonal_rows, _signs


@dataclass(frozen=True)
class NativePairCompletion:
    witness: TwoAxisWitness
    row_label: int
    column_label: int

    @property
    def globally_verified_rows(self):
        return self.row_label, self.witness.added_index

    @property
    def globally_verified_columns(self):
        return self.column_label, self.witness.added_index


@dataclass(frozen=True)
class NativePairFailure:
    row_label: int
    column_label: int
    row_class: int
    column_class: int
    reason: str


def _rectangle(twice_rows, twice_cols, row_border, col_border):
    if np.any(twice_rows % 2) or np.any(twice_cols % 2):
        raise ValueError("the class sums are not integral")
    row_margins = twice_rows // 2 + row_border
    col_margins = twice_cols // 2 + col_border
    if row_margins.sum() != col_margins.sum():
        raise ValueError("the two rectangle totals differ")
    if np.any((len(col_margins) + row_margins) % 2) or np.any((len(row_margins) + col_margins) % 2):
        raise ValueError("a rectangle margin has the wrong parity")
    return _fill_block(row_margins, col_margins)


def finish_native_pair(witness, row_label, column_label) -> NativePairCompletion | NativePairFailure:
    """Refill the unmarked corner for these two zero-based native labels.

    The earlier pivot and the chosen native line are each checked against
    every other line on its axis. A failed rectangle refers to this boundary
    and these labels. The original witness is untouched in either case.
    """
    if not isinstance(witness, TwoAxisWitness):
        raise ValueError("expected a two-axis sign witness")
    matrix = _signs(witness.matrix)
    a = _integer(witness.added_index)
    row_label, column_label = _integer(row_label), _integer(column_label)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not 0 < a < len(matrix):
        raise ValueError("invalid square or added index")
    if not 0 <= row_label < a or not 0 <= column_label < a:
        raise ValueError("chosen row and column must have native labels")
    if not _orthogonal_rows(matrix[:a + 1]) or not _orthogonal_rows(matrix[:, :a + 1].T):
        raise ValueError("the supplied native and added sign lines must have orthogonal Grams")

    z, w = matrix[a, :a].astype(np.int64), matrix[:a, a].astype(np.int64)
    y, v = -matrix[a, a:].astype(np.int64), -matrix[a:, a].astype(np.int64)
    pivot = y[0]
    p = y * matrix[row_label, a:]
    q = v * matrix[a:, column_label]
    lower = matrix[a + 1:, :a]
    right = matrix[:a, a + 1:].T
    row_total = v[1:] * (lower @ z)
    row_contrast = -v[1:] * (lower @ matrix[row_label, :a].astype(np.int64))
    column_total = y[1:] * (right @ w)
    column_contrast = -y[1:] * (right @ matrix[:a, column_label].astype(np.int64))

    result = matrix.copy()
    for row_class in (-1, 1):
        rows = np.flatnonzero(q[1:] == row_class)
        for column_class in (-1, 1):
            cols = np.flatnonzero(p[1:] == column_class)
            # Split total and contrast over the two sign classes. Where
            # the pinned border is in a class, subtract its entry −pivot.
            twice_rows = row_total[rows] + column_class * row_contrast[rows]
            twice_cols = column_total[cols] + row_class * column_contrast[cols]
            try:
                block = _rectangle(twice_rows, twice_cols, pivot * (p[0] == column_class),
                                   pivot * (q[0] == row_class))
            except ValueError as exc:
                return NativePairFailure(row_label, column_label, row_class, column_class, str(exc))
            result[np.ix_(a + 1 + rows, a + 1 + cols)] = v[1 + rows, None] * block * y[None, 1 + cols]

    chosen_rows, chosen_cols = [row_label, a], [column_label, a]
    n = len(matrix)
    expected_rows = np.zeros((n, 2), dtype=np.int64)
    expected_cols = np.zeros_like(expected_rows)
    expected_rows[chosen_rows, [0, 1]] = n
    expected_cols[chosen_cols, [0, 1]] = n
    if (not np.array_equal(result @ result[chosen_rows].astype(np.int64).T, expected_rows)
            or not np.array_equal(result.T @ result[:, chosen_cols].astype(np.int64), expected_cols)):
        raise ArithmeticError("the four global orthogonality checks failed")
    result.setflags(write=False)
    finished = replace(witness, matrix=result, globally_verified_added_lines=True, margin_failure=None)
    return NativePairCompletion(finished, row_label, column_label)
