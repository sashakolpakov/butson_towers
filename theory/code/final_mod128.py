"""A 128-modular sign matrix from twelve Hadamard cores and a field of order 331."""

import json

import numpy as np

from .dyadic_modular_orders import gram_report
from .modular_goethals_seidel import _pack_signs, _quaternion, _site_core, negative_positions


def packed_rows_5756():
    """Return 5756 packed sign rows, with a one bit denoting a positive entry."""
    core_sizes = (39, 423, 295) + (39,) * 9
    field_size = 331
    core_width = sum(core_sizes)
    width = core_width + field_size
    coefficients = np.ones((4, width, width), dtype=np.int8)
    coefficients[3, :core_width, :core_width] = -1

    cores = {}
    for size in set(core_sizes):
        cores[size] = np.array(
            [[2 * ((row >> j) & 1) - 1 for j in range(size)] for row in _site_core(size)],
            dtype=np.int8,
        )
    start = 0
    for size in core_sizes:
        end = start + size
        coefficients[:3, start:end, start:end] = -cores[size]
        coefficients[3, start:end, start:end] = 1 - 2 * np.eye(size, dtype=np.int8)
        start = end

    masks = negative_positions(field_size, 3, (6, 12, 10, 14))
    positions = np.arange(field_size)
    shifts = (positions[None, :] - positions[:, None]) % field_size
    for channel, (sign, mask) in enumerate(zip((-1, -1, -1, 1), masks)):
        word = np.array([1 - 2 * ((mask >> j) & 1) for j in range(field_size)], dtype=np.int8)
        coefficients[channel, core_width:, core_width:] = sign * word[shifts]

    matrix = np.block([list(row) for row in _quaternion(coefficients)])
    if matrix.shape != (5756, 5756) or not np.all(np.abs(matrix) == 1):
        raise ValueError("invalid order-5756 sign array")
    return _pack_signs(matrix)


def verify_5756():
    return gram_report(packed_rows_5756(), 128)


if __name__ == "__main__":
    print(json.dumps(verify_5756(), indent=2))
