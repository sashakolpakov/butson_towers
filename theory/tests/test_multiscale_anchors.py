import numpy as np
import pytest

from theory.code.multiscale_anchors import _symmetric_block, anchor_control, verify_anchors


def test_all_designated_rows_and_columns_at_order_1724():
    matrix, anchors = anchor_control()
    n = len(matrix)
    assert n == 1724 and n % 64 == 60  # All four dyadic digit corrections are present.
    assert np.array_equal(anchors, 24 * np.arange(8))
    assert np.all(matrix[0, :] == 1) and np.all(matrix[:, 0] == 1)
    assert np.array_equal(matrix, matrix.T)
    verify_anchors(matrix, anchors)
    target = np.zeros((len(anchors), n), dtype=np.int32)
    target[np.arange(len(anchors)), anchors] = n
    # Independent dense dot products, with widening before multiplication.
    for axis in (matrix, matrix.T):
        assert np.array_equal(axis[anchors].astype(np.int32) @ axis.T, target)


def test_proof_margin_interval_before_exact_filling():
    matrix, anchors = anchor_control(interior_margins=True)
    assert len(matrix) == 2492
    assert np.array_equal(matrix, matrix.T)
    verify_anchors(matrix, anchors)

@pytest.mark.parametrize(("size", "loops"), [(4, False), (5, False), (5, True)])
def test_cycle_repair_preserves_signed_margins(size, loops):
    block = np.full((size, size), -1, dtype=np.int8)
    indices = np.arange(size)
    block[indices, (indices + 1) % size] = 1
    if loops:
        np.fill_diagonal(block, 1)
    repaired = _symmetric_block(block)
    assert np.array_equal(repaired, repaired.T)
    assert np.array_equal(repaired.sum(axis=1), block.sum(axis=1))
    assert np.array_equal(repaired.sum(axis=0), block.sum(axis=0))
