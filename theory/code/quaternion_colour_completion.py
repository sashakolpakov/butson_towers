"""Recover the forced signs for a quaternion array with identity residue pattern.

Supply the edge colours on all but the final vertex. The last star is fixed
by the zero-XOR condition. Colours 0, 1, 2, 3 denote the axes 1, i, j, k.
"""

import numpy as np

from search.code.ambient_field_candidates import _quaternion
from theory.code.quaternion_bridge_exact import hamilton


def complete_colours(interior):
    """Return the unique symmetric edge colouring with zero XOR at every vertex."""
    edges = np.asarray(interior)
    if edges.shape == (0,):
        edges = np.empty((0, 0), dtype=np.uint8)
    if edges.ndim != 2 or edges.shape[0] != edges.shape[1] or len(edges) % 2:
        raise ValueError("the free edge colours must form an even-order square")
    if (not np.issubdtype(edges.dtype, np.integer) or np.any(edges < 0)
            or np.any(edges > 3) or np.any(edges.diagonal())
            or not np.array_equal(edges, edges.T)):
        raise ValueError("use symmetric colours from 0 to 3 with a zero diagonal")
    m = len(edges) + 1
    colours = np.zeros((m, m), dtype=np.uint8)
    colours[:-1, :-1] = edges
    last_star = np.bitwise_xor.reduce(colours[:-1, :-1], axis=1, initial=0)
    colours[-1, :-1] = colours[:-1, -1] = last_star
    return colours


def _forced_signs(colours):
    """Evaluate the sum-of-coordinates Gram congruence using row bit sets."""
    m = len(colours)
    masks = []
    for row in colours:
        low = sum(1 << k for k, colour in enumerate(row) if int(colour) & 1)
        high = sum(1 << k for k, colour in enumerate(row) if int(colour) & 2)
        masks.append((low, high))

    signs = np.ones((m, m), dtype=np.int8)
    for i, (low_i, high_i) in enumerate(masks):
        row_term = (m - 1) // 2 + (low_i | high_i).bit_count()
        for j, (low_j, high_j) in enumerate(masks):
            if i == j:
                continue
            # For e_x e_y the sign bit is x1*y1 + x2*y2 + x2*y1.
            # Conjugating e_y adds one precisely when y is nonzero.
            products = (low_j & low_i) ^ (high_j & high_i) ^ (high_j & low_i)
            bit = row_term + int(colours[i, j] != 0) + products.bit_count()
            signs[i, j] = 1 - 2 * (bit % 2)
    return signs


def sign_candidate(interior):
    """Build the real sign matrix dictated by the colouring; its Gram can fail."""
    colours = complete_colours(interior)
    signs = _forced_signs(colours)
    axes = np.eye(4, dtype=int)
    blocks = np.array([_quaternion(*hamilton((1, 1, 1, 1), axis)) for axis in axes],
                      dtype=np.int8)
    entries = blocks[colours] * signs[:, :, None, None]
    diagonal = np.arange(len(colours))
    entries[diagonal, diagonal] = _quaternion(-1, 1, 1, 1)
    return entries.transpose(0, 2, 1, 3).reshape(4 * len(colours), -1)


def hadamard_from_colours(interior):
    """Return the real Hadamard matrix if the colouring passes the full Gram test."""
    matrix = sign_candidate(interior)
    words = []
    for row in matrix:
        word = int.from_bytes(np.packbits(row < 0).tobytes(), "big")
        if any((word ^ earlier).bit_count() != len(matrix) // 2 for earlier in words):
            return None
        words.append(word)
    return matrix
