"""Integral frames of prescribed squared norm from an eight-sheet Hadamard donor."""

import operator

import numpy as np

from search.code.ambient_field_candidates import _four_squares, _quaternion
from search.code.dyadic_partial_lift import sylvester


def integral_near_sign_frame(donor, order, dimension=None):
    """Construct a dimension-square integer matrix with both Grams equal to order I.

    The core coordinates are ordered by sheet, then donor index. Any remaining
    coordinates follow in consecutive quaternion blocks of four.
    """
    order = operator.index(order)
    dimension = order if dimension is None else operator.index(dimension)
    donor = np.asarray(donor)
    if donor.ndim != 2 or donor.shape[0] == 0 or donor.shape[0] != donor.shape[1]:
        raise ValueError("the donor must be a nonempty square matrix")
    if not np.all((donor == 1) | (donor == -1)):
        raise ValueError("the donor must have sign entries")
    donor = donor.astype(np.int64, copy=False)
    width = len(donor)
    if not np.array_equal(donor @ donor.T, width * np.eye(width, dtype=np.int64)):
        raise ValueError("the donor must have orthogonal rows")
    core = 8 * width
    if min(order, dimension) < core or order % 4 or dimension % 4:
        raise ValueError("order and dimension must be multiples of four at least eight times the donor width")

    units = [_quaternion(*v) for v in np.eye(4, dtype=np.int64)]
    zero = np.zeros((4, 4), dtype=np.int64)
    j0, j1, j2, j3 = [np.block([[zero, unit], [-unit.T, zero]]) for unit in units]
    weights = _four_squares((order - core) // 4)
    walsh = sylvester(8)
    twice_correction = walsh @ sum(x * matrix for x, matrix in zip(
        weights, (j0 + j1, j0 - j1, j2 + j3, j2 - j3),
    ))
    correction = twice_correction // 2

    frame = np.zeros((dimension, dimension), dtype=np.int64)
    diagonal = np.arange(width)
    for i in range(8):
        for j in range(8):
            block = frame[i*width:(i+1)*width, j*width:(j+1)*width]
            block[:] = walsh[i, j] * (donor if j < 4 else donor.T)
            block[diagonal, diagonal] += correction[i, j]

    if dimension > core:
        padding_block = 2 * _quaternion(*_four_squares(order // 4))
        for start in range(core, dimension, 4):
            frame[start:start+4, start:start+4] = padding_block
    return frame
