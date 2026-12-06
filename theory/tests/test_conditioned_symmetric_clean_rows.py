"""Exact endpoint and second-moment controls with four frozen Walsh rows."""
from itertools import product

import numpy as np


def walsh_witness_and_rectangles():
    # The first four rows distinguish sites by their two low bits.
    h = np.array([[1]], dtype=np.int64)
    for _ in range(6):
        h = np.block([[h, h], [h, -h]])
    rows = [4, 8]
    column_pairs = ([5, 9], [6, 10])
    panel = h[:, :4]
    directions = []
    for cols in column_pairs:
        np.testing.assert_array_equal(panel[rows[0]], panel[rows[1]])
        np.testing.assert_array_equal(panel[cols[0]], panel[cols[1]])
        block = h[np.ix_(rows, cols)]
        assert np.all(block.sum(axis=0) == 0) and np.all(block.sum(axis=1) == 0)
        direction = np.zeros_like(h)
        direction[np.ix_(rows, cols)] = block
        directions.append(direction)
    return h, directions


def test_symmetric_conditional_switches_keep_the_frozen_lines_and_conditioning():
    witness, forward = walsh_witness_and_rectangles()
    n = len(witness)
    identity = np.eye(n, dtype=np.int64)
    marked = slice(0, 4)
    panel = witness[:, marked]
    head = panel[marked]
    tail = panel[4:]
    np.testing.assert_array_equal(witness @ witness.T, n * identity)
    np.testing.assert_array_equal(panel.T @ panel, n * identity[:4, :4])
    symmetric_directions = [direction + direction.T for direction in forward]

    for bits in product((0, 1), repeat=2):
        change = -2 * sum(bit * direction for bit, direction in zip(bits, symmetric_directions))
        endpoint = witness + change
        np.testing.assert_array_equal(endpoint, endpoint.T)
        assert np.all(np.abs(endpoint) == 1)
        np.testing.assert_array_equal(endpoint[:, marked], panel)
        assert np.trace(endpoint) == np.trace(head) == 0
        np.testing.assert_array_equal(endpoint[4:, 4:] @ tail, -tail @ head)
        np.testing.assert_array_equal(endpoint @ panel, n * identity[:, marked])

        defect = endpoint @ endpoint.T - n * identity
        np.testing.assert_array_equal(defect[marked], 0)
        np.testing.assert_array_equal(defect[:, marked], 0)
        np.testing.assert_array_equal(defect @ panel, 0)
        assert (np.any(defect[4:, 4:]) == bool(sum(bits)))
        # The symmetric change has norm at most sqrt(32) in every outcome
        # by this polynomial; hence the endpoint has least singular value
        # at least 8-sqrt(32)>0, even when its complementary Gram is wrong.
        np.testing.assert_array_equal(change @ change @ change, 16 * sum(bits) * change)


def test_fair_bipartite_roundings_with_shared_rows_have_additive_variance():
    _, directions = walsh_witness_and_rectangles()
    rows = [4, 8]
    cols = [5, 9, 6, 10]
    blocks = [direction[np.ix_(rows, cols)] for direction in directions]
    vectors = [block.ravel() for block in blocks]
    covariance = sum(np.outer(v, v) for v in vectors)
    row_variance = sum(block @ block.T for block in blocks)
    col_variance = sum(block.T @ block for block in blocks)
    # Because these blocks have shared rows, their mixed column product
    # is nonzero in a single draw. Independence cancels it in the mean.
    assert np.any(blocks[0].T @ blocks[1])

    twice_errors = []
    for signs in product((-1, 1), repeat=2):
        twice_error = sum(sign * block for sign, block in zip(signs, blocks))
        bits = (1 + twice_error) // 2
        assert np.all((bits == 0) | (bits == 1))
        for pair in (bits[:, :2], bits[:, 2:]):
            np.testing.assert_array_equal(pair.sum(axis=0), [1, 1])
            np.testing.assert_array_equal(pair.sum(axis=1), [1, 1])
        twice_errors.append(twice_error)

    # Uniformly enumerate all four outcomes. The binary center is 1/2,
    # so all calculations use twice the error and integer numerators.
    np.testing.assert_array_equal(sum(twice_errors), 0)
    np.testing.assert_array_equal(
        sum(np.outer(error.ravel(), error.ravel()) for error in twice_errors),
        4 * covariance,
    )
    np.testing.assert_array_equal(sum(e @ e.T for e in twice_errors), 4 * row_variance)
    np.testing.assert_array_equal(sum(e.T @ e for e in twice_errors), 4 * col_variance)
    np.testing.assert_array_equal(np.diag(covariance), np.ones(8, dtype=int))
    np.testing.assert_array_equal(col_variance[:2, 2:], 0)
    np.testing.assert_array_equal(np.diag(row_variance), [4, 4])
    np.testing.assert_array_equal(np.diag(col_variance), [2, 2, 2, 2])


def test_class_permutations_give_exact_mean_gram_with_positive_energy_in_every_draw():
    witness, directions = walsh_witness_and_rectangles()
    n = len(witness)
    changed = witness - 2 * (directions[0] + directions[0].T)
    defect = changed @ changed.T - n * np.eye(n, dtype=np.int64)
    tail = witness[4:, :4]
    _, labels = np.unique(tail, axis=0, return_inverse=True)
    indicators = np.eye(labels.max() + 1, dtype=np.int64)[labels]
    assert np.all(indicators.sum(axis=0) > 1)
    np.testing.assert_array_equal(changed[:, :4], witness[:, :4])
    np.testing.assert_array_equal(changed[4:, 4:] @ indicators, witness[4:, 4:] @ indicators)
    np.testing.assert_array_equal(defect[:4], 0)
    np.testing.assert_array_equal(np.diag(defect), 0)
    # Averaging the row and column indices by the same within-class
    # permutations makes every off-diagonal class pair constant. These
    # are its orbit sums: diagonal entries have already been removed.
    np.testing.assert_array_equal(indicators.T @ defect[4:, 4:] @ indicators, 0)
    # Every permutation keeps this positive Frobenius energy unchanged.
    assert np.sum(defect * defect) > 0


def test_compressed_gram_rejects_a_nonsingleton_fibre_and_a_switch_escapes_it():
    witness, _ = walsh_witness_and_rectangles()
    n, d = len(witness), 4
    tail = witness[d:, :d]
    root = witness[d:, d:].copy()
    labels = np.arange(d, n) % 8
    indicator = np.eye(8, dtype=np.int64)[labels]
    patterns = np.column_stack([tail[labels == label][0] for label in range(8)])
    np.testing.assert_array_equal(tail, indicator @ patterns.T)
    multiplicities = indicator.T @ indicator
    assert np.min(np.diag(multiplicities)) > 1
    target = n * multiplicities - multiplicities @ patterns.T @ patterns @ multiplicities
    original = root @ indicator
    np.testing.assert_array_equal(original.T @ original, target)

    # Global Walsh sites 16,32 have identical label and diagonal sign.
    i, j = 16 - d, 32 - d
    assert labels[i] == labels[j] and root[i, i] == root[j, j]
    np.testing.assert_array_equal(original[i], original[j])
    a = np.eye(8, dtype=np.int64)[1] - np.eye(8, dtype=np.int64)[5]
    np.testing.assert_array_equal(patterns @ a, 0)
    gram_by_orientation = []
    failed = None
    for sign, global_sites in [(1, [33, 21]), (-1, [17, 37])]:
        changed = root.copy()
        selected = np.array(global_sites) - d
        at = np.ix_(selected, [i, j])
        changed[at] = changed[at][:, ::-1]
        changed[np.ix_([i, j], selected)] = changed[at].T
        np.testing.assert_array_equal(changed, changed.T)
        np.testing.assert_array_equal(np.diag(changed), np.diag(root))
        np.testing.assert_array_equal(changed @ tail, root @ tail)
        actual = changed @ indicator
        expected = original.copy()
        expected[i] -= 2 * sign * a
        expected[j] += 2 * sign * a
        np.testing.assert_array_equal(actual, expected)
        np.testing.assert_array_equal(indicator.T @ actual, indicator.T @ original)
        gram = actual.T @ actual
        np.testing.assert_array_equal(gram - target, 8 * np.outer(a, a))
        gram_by_orientation.append(gram)
        failed = changed
    np.testing.assert_array_equal(sum(gram_by_orientation) - 2 * target, 16 * np.outer(a, a))

    # The positive residual rules out a Hadamard completion for every square
    # with these very same signed margins. Exhibit another member of the fibre.
    rows, cols = np.array([20, 36]) - d, np.array([22, 38]) - d
    assert labels[rows[0]] == labels[rows[1]] and labels[cols[0]] == labels[cols[1]]
    rectangle = failed[np.ix_(rows, cols)]
    assert np.all(rectangle.sum(axis=0) == 0) and np.all(rectangle.sum(axis=1) == 0)
    same_margins = failed.copy()
    same_margins[np.ix_(rows, cols)] *= -1
    same_margins[np.ix_(cols, rows)] *= -1
    assert np.any(same_margins != failed)
    np.testing.assert_array_equal(same_margins @ indicator, failed @ indicator)
    np.testing.assert_array_equal(same_margins @ tail, root @ tail)

    # At the failed endpoint the two margins now agree modulo four. Undoing
    # half their difference is the midpoint switch of the lemma.
    recorded = failed @ indicator
    half_difference = (recorded[i] - recorded[j]) // 2
    assert np.any(half_difference) and np.all(half_difference % 2 == 0)
    np.testing.assert_array_equal(
        target - recorded.T @ recorded, -2 * np.outer(half_difference, half_difference),
    )
