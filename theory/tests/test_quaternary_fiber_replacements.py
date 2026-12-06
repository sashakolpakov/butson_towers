from itertools import product

import numpy as np
import pytest

from theory.code.finite_mod128 import paley_exponents
from theory.code.quaternary_fiber_replacements import prepare_fiber_replacements


def walsh(n):
    return np.array([[2 * ((i & j).bit_count() % 2) for j in range(n)] for i in range(n)])


def conference(q):
    return (1 - paley_exponents(q)) % 4


def check_gram(frame):
    rows, width = frame.shape
    real = np.array([1, 0, -1, 0])[frame]
    imag = np.array([0, 1, 0, -1])[frame]
    np.testing.assert_array_equal(real @ real.T + imag @ imag.T, width * np.eye(rows, dtype=int))
    np.testing.assert_array_equal(imag @ real.T, real @ imag.T)


def test_ordered_pairs_and_independent_fibers():
    plan = prepare_fiber_replacements(conference(29), walsh(8), conference(5), walsh(64), 3)
    assert plan.native.shape == (30, 3102)
    assert plan.pivot_count == 3
    assert plan.take + 3 <= plan.fiber_count
    check_gram(plan.native)
    ordinary = tuple(range(plan.take))
    switches = [ordinary[:i] + ordinary[i+1:] + (plan.take + i,) for i in range(3)]
    for i, switched in enumerate(switches):
        assert np.count_nonzero(plan.row(i, ordinary) != plan.row(i, switched)) == 16
    for choices in product(*[(ordinary, switched) for switched in switches]):
        frame = plan.frame(choices)
        assert frame.shape == (33, 3102)
        np.testing.assert_array_equal(frame[:30], plan.native)
        check_gram(frame)
    np.testing.assert_array_equal(plan.frame(), plan.frame([ordinary] * 3))


def test_multiple_parallel_replacements_and_rephased_inputs():
    # 2*4 - 10 = -2 needs two parallel size-four fibers per copy.
    head, first, second, outer = conference(5), walsh(4), conference(9), walsh(32)
    matrices = (head, first, second, outer)
    phased = [(m + np.arange(len(m))[:, None] + np.arange(len(m))[None, :]) % 4
              for m in matrices]
    plan = prepare_fiber_replacements(*phased, 2)
    assert plan.native.shape == (6, 1286)
    check_gram(plan.frame([range(plan.take), range(plan.fiber_count - plan.take, plan.fiber_count)]))


def test_single_pivot_and_empty_selection():
    # The marker itself supplies the entire required mask for a=2,b=4,u=2.
    plan = prepare_fiber_replacements(walsh(2), walsh(2), walsh(2), walsh(1), 1)
    assert plan.take == 0
    check_gram(plan.frame([[]]))


def test_reject_invalid_inputs_and_donor_slack():
    head, first, second, outer = conference(5), walsh(4), conference(9), walsh(32)
    for matrix in ([], first[:, :3], first.astype(float), first + 4, np.zeros_like(first)):
        with pytest.raises(ValueError):
            prepare_fiber_replacements(head, matrix, second, outer, 2)
    for pivots in (0, 5, 1.5):
        with pytest.raises(ValueError, match="pivot_count"):
            prepare_fiber_replacements(head, first, second, outer, pivots)
    with pytest.raises(ValueError, match="gcd"):
        prepare_fiber_replacements(head, first, walsh(8), outer, 2)
    with pytest.raises(ValueError, match="ordinary donor labels"):
        prepare_fiber_replacements(conference(29), walsh(4), conference(5), walsh(8), 3)
    with pytest.raises(ValueError, match="optional fibers"):
        prepare_fiber_replacements(head, first, second, walsh(16), 2)
    with pytest.raises(ValueError, match="reserved outer slices"):
        prepare_fiber_replacements(head, first, second, walsh(8), 2)


def test_selection_errors_and_returned_rows_are_independent():
    plan = prepare_fiber_replacements(conference(5), walsh(4), conference(9), walsh(32), 2)
    choice = list(range(plan.take))
    for invalid, message in (
        (choice[:-1], "exactly"),
        ([0] * plan.take, "duplicate"),
        (choice[:-1] + [plan.fiber_count], "fiber IDs"),
        (choice[:-1] + [0.5], "must be an integer"),
    ):
        with pytest.raises(ValueError, match=message):
            plan.row(0, invalid)
    with pytest.raises(ValueError, match="pivot must"):
        plan.row(2, choice)
    with pytest.raises(ValueError, match="each of the 2"):
        plan.frame([choice])
    row = plan.row(0, choice)
    row[:] = 0
    assert plan.row(0, choice).any()
