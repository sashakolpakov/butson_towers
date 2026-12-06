"""Width-198 replay for the real-tail conference extension theorem."""

from itertools import combinations, product

import numpy as np

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.walsh_head_sections import _walsh


def _parts_at_pivot(pivot, head, tail, second_factor):
    """Build both integer parts of every row, indexed by the two independent masks."""
    block = tail[pivot].reshape(4, 12, 4)
    optional = [(u, z) for u in range(1, 12) for z in (0, 1)]
    omissions = list(combinations(optional, 2))
    imaginary_fibers = list(product(range(4), (2, 3)))
    shape = (len(omissions), len(imaginary_fibers), 198)
    real = np.empty(shape, dtype=np.int16)
    imag = np.zeros(shape, dtype=np.int16)
    real[..., :6] = head[pivot]

    for omit, removed in enumerate(omissions):
        real_tail = -block.copy()
        real_tail[:, :, :2] = block[:, :, :2]
        for u, z in removed:
            real_tail[:, u, z] = -block[:, u, z]
        real[omit, :, 6:] = real_tail.reshape(-1)

    real_tail = real[..., 6:].reshape(*shape[:2], 4, 12, 4)
    imag_tail = imag[..., 6:].reshape(*shape[:2], 4, 12, 4)
    phase = second_factor[pivot] * second_factor[pivot + 2]
    for turn, (l, z) in enumerate(imaginary_fibers):
        real_tail[:, turn, l, :, z] = 0
        imag_tail[:, turn, l, :, z] = block[l, :, z] * phase

    real_tail[:, :, 0, 0, pivot] = 0
    imag_tail[:, :, 0, 0, pivot] = 1
    assert np.all(real**2 + imag**2 == 1)
    assert np.all(np.count_nonzero(imag, axis=-1) == 13)
    words = (2 * real + imag).reshape(-1, 198)
    assert len(np.unique(words, axis=0)) == len(words) == 1848

    # Each row equals a real-mask choice plus an imaginary-mask choice
    # minus their shared baseline. Checking products on these generating
    # rows certifies every one of the 1848² cross-pivot products.
    generators = []
    for part in (real, imag):
        np.testing.assert_array_equal(part, part[:, :1] + part[:1, :] - part[:1, :1])
        generators.append(np.concatenate([part[:, 0], part[0, 1:]], axis=0))
    return tuple(generators)


def _check_product(left, right, expected_real):
    lr, li = left
    rr, ri = right
    np.testing.assert_array_equal(lr @ rr.T + li @ ri.T, expected_real)
    np.testing.assert_array_equal(li @ rr.T, lr @ ri.T)


def test_independent_fiber_choices_at_width_198():
    small = paley_quaternary_donor(5)
    conference = np.array([1, 0, -1, 0], dtype=np.int16)[small]
    identity = np.eye(6, dtype=np.int16)
    walsh = 1 - _walsh(4, 4).astype(np.int16)
    unit_block = np.array([[-1, 1], [1, 1]], dtype=np.int16)
    second_factor = np.kron(conference, walsh[:2, :2]) + np.kron(identity, unit_block)
    second_factor *= second_factor[:, :1]
    second_factor *= second_factor[:1, :]
    np.testing.assert_array_equal(second_factor @ second_factor.T, 12 * np.eye(12, dtype=int))

    labels = [(0, 0, 0), (1, 1, 0), (2, 4, 0), (2, 4, 1), (2, 4, 3), (2, 4, 2)]
    donor = np.kron(np.kron(walsh, second_factor), walsh).reshape(4, 12, 4, 192)
    tail = np.stack([donor[label] for label in labels])
    head = conference + identity
    np.testing.assert_array_equal(tail[:, :2], head[:, :2])
    native = (np.hstack([conference, tail]), np.hstack([identity, np.zeros_like(tail)]))
    _check_product(native, native, 198 * identity)

    pools = [_parts_at_pivot(pivot, head, tail, second_factor) for pivot in (0, 1)]
    for pool in pools:
        _check_product(pool, native, 0)
    _check_product(pools[0], pools[1], 0)
