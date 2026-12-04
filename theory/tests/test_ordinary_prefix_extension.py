import numpy as np
import pytest

from theory.code.ordinary_prefix_extension import ordinary_prefix_extension


def python_gram(matrix):
    columns = list(zip(*matrix.tolist()))
    return [[sum(x*y for x, y in zip(left, right)) for right in columns] for left in columns]


@pytest.mark.parametrize('method,options', [('digits', {}), ('flat', {'side': 8})])
def test_nondegenerate_feedback_and_fixed_final_reserve(method, options):
    prefix = np.array([[1, 1, 1], [1, 1, -1], [-1, -1, 1], [-1, -1, -1]])
    lengths = (16, 32)
    target = 1024
    seed = 7003
    frame = ordinary_prefix_extension(prefix, target, lengths, seed=seed, method=method, **options)
    # Recompute the two proposals independently from the assembled rows.
    expected = prefix.copy()
    rng = np.random.default_rng(seed)
    for length in lengths:
        gram = np.array(python_gram(expected))
        np.fill_diagonal(gram, 0)
        assert np.any(gram)
        cov = np.sin(-np.pi * gram / (2 * length))
        np.fill_diagonal(cov, 1)
        normal = rng.standard_normal((length, 3)) @ np.linalg.cholesky(cov).T
        expected = np.vstack((expected, np.where(normal >= 0, 1, -1)))
    assert np.array_equal(frame[:len(expected)], expected)
    assert frame.shape == (target, 3)
    assert set(frame.flatten()) == {-1, 1}
    assert python_gram(frame) == [[target, 0, 0], [0, target, 0], [0, 0, target]]


def test_singular_covariance_gives_exact_anticorrelation():
    frame = ordinary_prefix_extension([[1, 1]] * 4, 8, [4], seed=317)
    assert np.array_equal(frame[4:, 0], -frame[4:, 1])
    assert python_gram(frame) == [[8, 0], [0, 8]]


def test_empty_prefix_and_finished_prefix():
    frame = ordinary_prefix_extension([], 64, width=5)
    assert python_gram(frame) == (64 * np.eye(5, dtype=int)).tolist()
    assert np.array_equal(ordinary_prefix_extension(frame, 64), frame)


def test_feedback_and_final_capacity_failures():
    with pytest.raises(ValueError, match='branch'):
        ordinary_prefix_extension([[1, 1]] * 5, 64, [4])
    with pytest.raises(ValueError, match='positive semidefinite'):
        ordinary_prefix_extension([[1, 1, 1]] * 4, 64, [4])
    with pytest.raises(ValueError, match='reserve'):
        ordinary_prefix_extension([[1, 1]] * 3, 4)
    with pytest.raises(ValueError, match='no reserve'):
        ordinary_prefix_extension([[1, 1]] * 4, 4)
    with pytest.raises(ValueError, match='exceed'):
        ordinary_prefix_extension([[1, 1]] * 4, 8, [8])
    with pytest.raises(ValueError, match='positive'):
        ordinary_prefix_extension([[1, 1]], 8, [0])
    with pytest.raises(ValueError, match='bound'):
        ordinary_prefix_extension([[1, 1]] * 3, 32, bound=0)
    with pytest.raises(ValueError, match='integer'):
        ordinary_prefix_extension([[1.0]], 8)


@pytest.mark.parametrize('caps', [
    {'spectral_bounds': [0]},
    {'final_entry_bound': 0.5},
])
def test_checked_stage_redraws_from_the_same_prefix(caps):
    prefix = [[1, 1]] * 4
    with pytest.raises(ValueError, match='stage 1: no draw.*budget 1'):
        ordinary_prefix_extension(prefix, 12, [8], seed=0, **caps)
    frame = ordinary_prefix_extension(prefix, 12, [8], attempts=2, seed=0, **caps)
    covariance = np.array([[1, -np.sqrt(0.5)], [-np.sqrt(0.5), 1]])
    rng = np.random.default_rng(0)
    proposals = [np.where(rng.standard_normal((8, 2)) @ np.linalg.cholesky(covariance).T >= 0,
                          1, -1) for _ in range(2)]
    assert [python_gram(np.vstack((prefix, draw)))[0][1] for draw in proposals] == [-2, 0]
    assert np.array_equal(frame, np.vstack((prefix, proposals[1])))
    assert python_gram(frame) == [[12, 0], [0, 12]]


def test_check_schedule_validation():
    for options in ({'attempts': 0}, {'spectral_bounds': []}, {'spectral_bounds': [-1]},
                    {'spectral_bounds': [np.nan]}, {'final_entry_bound': -1},
                    {'materialize': False}):
        with pytest.raises(ValueError):
            ordinary_prefix_extension([[1, 1]], 64, [8], **options)
