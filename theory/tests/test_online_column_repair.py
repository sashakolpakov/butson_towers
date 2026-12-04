import numpy as np
import pytest

from theory.code.online_column_repair import OnlineColumnRepair
from theory.code.scarpis_extension import paley_core


WORDS = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]])


def assert_clean(matrix, labels):
    if labels:
        cols = matrix[:, list(labels)].astype(np.int64)
        expected = np.eye(matrix.shape[1], dtype=np.int64)[list(labels)] * matrix.shape[0]
        np.testing.assert_array_equal(cols.T @ matrix, expected)


def test_adaptive_promotions_preserve_each_old_gram_after_each_column_write():
    repair = OnlineColumnRepair(np.empty((0, 28), dtype=int), 3, 4, 1, {4: WORDS})
    for rank in range(3):
        before = repair.matrix
        marked = repair.marked
        outside = [j for j in range(28) if j not in marked]
        # The next label is selected only after inspecting the current square.
        label = max(outside, key=lambda j: (int(sum(before[:, j])), j))
        old_cols = before[:, list(marked)].copy()
        preview = before.copy()
        for step, (j, col) in enumerate(repair.planned_moves(label)):
            if step == 0:
                assert j == label
            assert j not in marked
            preview[:, j] = col
            np.testing.assert_array_equal(preview[:, list(marked)], old_cols)
            assert_clean(preview, marked)
        np.testing.assert_array_equal(repair.matrix, before)
        repair.activate(label)
        assert repair.marked == (*marked, label)
        np.testing.assert_array_equal(repair.matrix, preview)
        assert_clean(preview, repair.marked)
        if rank == 1:
            # The first three four-row blocks are rank matchings, the last
            # three are stars. One score of -4 moves from star 0 to a match.
            old = marked[0]
            def scores(square):
                return (square[4:, old] * square[4:, label]).reshape(6, 4).sum(axis=1)
            np.testing.assert_array_equal(scores(before), [0, 0, 0, -4, 0, 0])
            new_scores = scores(preview)
            assert sorted(new_scores[:3]) == [-4, 0, 0] and not new_scores[3:].any()


def test_failed_request_leaves_state_intact():
    repair = OnlineColumnRepair(np.ones((4, 32), dtype=int), 3, 4, 1, {4: WORDS})
    baseline = repair.matrix
    with pytest.raises(ValueError, match="score exceeds"):
        repair.activate(7)
    assert repair.marked == ()
    np.testing.assert_array_equal(repair.matrix, baseline)


def test_disjoint_pairs_share_a_matching_and_each_receives_its_coarse_and_fine_scores():
    # Seven families of 36 rows, four parity rows, and eight frozen rows.
    n = 264
    frozen = np.random.default_rng(719).choice([-1, 1], size=(8, n))
    frozen[:, :4] = 1
    words8 = np.block([[WORDS, WORDS], [WORDS, -WORDS]])
    words12 = np.ones((12, 12), dtype=int)
    words12[1:, 1:] = paley_core(11)[0]
    repair = OnlineColumnRepair(frozen, 4, 8, 2, {8: words8, 12: words12})
    for label in range(4):
        old = repair.matrix[:, :label]
        repair.activate(label)
        np.testing.assert_array_equal(repair.matrix[:, :label], old)
        assert_clean(repair.matrix, repair.marked)

    square = repair.matrix
    counts = np.zeros(3, dtype=int)
    for i in range(4):
        for j in range(i):
            correlations = (square[12:, i] * square[12:, j]).reshape(7, 36)
            scores = correlations.sum(axis=1)
            assert sorted(scores[:3]) == [-12, 0, 0] and not scores[3:].any()
            family = int(np.argmin(scores))
            counts[family] += 1
            split = np.split(correlations[family], [8, 16, 24])
            assert [int(block.sum()) for block in split] == [-8, 0, 8, -12]
    np.testing.assert_array_equal(counts, [2, 2, 2])


def test_checks_libraries_dimensions_and_existing_labels():
    with pytest.raises(ValueError, match="not orthogonal"):
        OnlineColumnRepair(np.empty((0, 28)), 3, 4, 1, {4: np.ones((4, 4))})
    with pytest.raises(ValueError, match="admissible square"):
        OnlineColumnRepair(np.empty((0, 32)), 3, 4, 1, {4: WORDS})
    repair = OnlineColumnRepair(np.empty((0, 8)), 1, 4, 1, {4: WORDS})
    repair.activate(0)
    assert_clean(repair.matrix, [0])
    for label in (0, 1, -1):
        with pytest.raises(ValueError, match="available"):
            repair.activate(label)
