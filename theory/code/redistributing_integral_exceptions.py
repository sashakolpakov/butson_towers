"""Spread the exceptional entries of an eight-sheet integral frame."""

from itertools import combinations

import numpy as np

from search.code.dyadic_partial_lift import sylvester
from theory.code.integral_near_sign_frames import integral_near_sign_frame


def redistributed_integral_frame(donor, order, *, rows_only=False):
    """Apply the row changes and, unless rows_only is set, the column changes."""
    width = len(donor)
    padding = order - 8 * width
    if padding > width:
        raise ValueError("the mixing requires at most one padded coordinate per donor row")
    frame = integral_near_sign_frame(donor, order)
    if not padding:
        return frame

    # At a fixed inner coordinate, the core has just two possible column
    # parities on the four sheets that use the untransposed donor.
    parity = frame[:8 * width:width, :4 * width:width] % 2
    left, right = next((i, j) for i, j in combinations(range(4), 2)
                       if np.array_equal(parity[:, i], parity[:, j]))
    walsh = sylvester(4)
    core = 8 * width
    magnitudes = np.abs(frame[core, core:core + 4])
    translation = int(magnitudes.argmax()) ^ int(magnitudes.argmin())
    padded_pairs = [(base + j, base + (j ^ translation))
                    for base in range(core, order, 4)
                    for j in range(4) if j < (j ^ translation)]
    for inner, (first, second) in enumerate(padded_pairs):
        rows = [inner, 4 * width + inner, first, second]
        numerators = walsh @ frame[rows, :]
        if np.any(numerators % 2):
            raise ArithmeticError("nonintegral row change")
        frame[rows, :] = numerators // 2
    if rows_only:
        return frame

    for inner, (first, second) in enumerate(padded_pairs, start=padding // 2):
        cols = [left * width + inner, right * width + inner, first, second]
        numerators = frame[:, cols] @ walsh
        if np.any(numerators % 2):
            raise ArithmeticError("nonintegral column change")
        frame[:, cols] = numerators // 2
    return frame
