from functools import reduce
from itertools import combinations
from operator import xor

import numpy as np
import pytest

from theory.code.quaternary_two_banks import _maximum_mixture_chain, select_quaternary_two_banks


def phase_row(text):
    return tuple(map(int, text))


def subsets(items):
    return [frozenset(subset) for size in range(len(items) + 1)
            for subset in combinations(items, size)]


def test_cut_components_describe_all_maximum_mixtures_of_every_three_by_three_graph():
    vertices = range(6)
    edges = [(a, b) for a in range(3) for b in range(3, 6)]
    choices = subsets(vertices)
    for bits in range(1 << len(edges)):
        graph = [(a, b) for k, (a, b) in enumerate(edges) if bits & (1 << k)]
        adjacent = [tuple(b - 3 for c, b in graph if c == a) for a in range(3)]
        initial, free = _maximum_mixture_chain(adjacent, 3)
        feasible = [c for c in choices if all(a not in c or b not in c for a, b in graph)]
        height = max(map(len, feasible))
        maxima = {c for c in feasible if len(c) == height}
        assert initial in maxima
        chain = [initial]
        for component in free:
            assert len(component & {0, 1, 2}) == len(component & {3, 4, 5})
            chain.append(chain[-1] ^ component)
        assert set(chain) <= maxima
        toggles = {initial.symmetric_difference(frozenset().union(*some))
                   for some in subsets(free)}
        assert set(feasible) & toggles == maxima

        # Prefix parity shifts and arbitrary, coupled vertex masks.
        for masks in ((1, 3, 7, 2, 0, 7), (4, 4, 4, 4, 4, 4)):
            for shift in (0, 4):
                def nonzero(c):
                    return bool(reduce(xor, (masks[i] for i in c), shift))
                assert any(map(nonzero, chain)) == any(map(nonzero, maxima))


def assert_square_gram(result, retained):
    full = np.array(result.square.tolist(), dtype=int)
    assert [tuple(row) for row in full[:len(retained)]] == list(retained)
    n = full.shape[1]
    real = np.array([1, 0, -1, 0])[full]
    imag = np.array([0, 1, 0, -1])[full]
    assert np.array_equal(real @ real.T + imag @ imag.T, n * np.eye(n, dtype=int))
    assert np.array_equal(real @ imag.T, imag @ real.T)


def test_two_failed_width_six_mixtures_have_a_completable_common_prefix():
    first = (0,) * 6
    a, b = map(phase_row, ("000222", "002022"))
    result = select_quaternary_two_banks([first], [a], [b])
    assert result.maximum_height == 2 and result.exchange_sizes == (1,)
    assert result.certificate == "one_row_exchange" and set(result.exchange_pair) == {a, b}
    assert result.maximum_prefix == (first, result.exchange_pair[0])
    assert_square_gram(result, [first])
    for bad in (a, b):
        one = select_quaternary_two_banks([first], [bad], [])
        assert one.certificate == "no_certificate" and one.square is None
        assert one.maximum_prefix == (first, bad)


def test_nonzero_mask_is_found_after_the_minimum_cut_even_with_coupled_change():
    first = (0,) * 6
    good, bad = map(phase_row, ("021313", "000222"))
    result = select_quaternary_two_banks([first], [good], [bad])
    assert result.exchange_sizes == (1,) and result.certificate == "nonzero_mask_sum"
    assert_square_gram(result, (first, good))
    # A genuine two-for-two component cannot be seen by single vertex flips.
    initial, free = _maximum_mixture_chain([(0, 1), (0, 1)], 2)
    assert initial == {2, 3} and free == (frozenset(range(4)),)
    masks = [1, 2, 4, 4]
    assert reduce(xor, (masks[i] for i in initial)) == 0
    assert reduce(xor, (masks[i] for i in initial ^ free[0])) == 3


def test_projectively_shared_lines_move_into_the_common_prefix():
    prefix = tuple(map(phase_row, ("0000000000", "0211113333", "0132202200", "0323012120")))
    a, b, c = map(phase_row, ("0301232021", "0122030321", "0120322002"))
    rotated = tuple((e + 3) % 4 for e in a)
    result = select_quaternary_two_banks(prefix, [a, b], [rotated, c])
    assert result.maximum_height == 7 and result.maximum_prefix == (*prefix, a, b, c)
    assert result.exchange_sizes == () and result.certificate == "at_most_three_missing"
    assert_square_gram(result, result.maximum_prefix)
    small = select_quaternary_two_banks(prefix, [], [])
    assert small.maximum_height == len(prefix) and small.certificate == "no_certificate"


def test_reject_malformed_frame_or_bank():
    first = (0,) * 6
    good = phase_row("000222")
    with pytest.raises(ValueError, match="internally perpendicular"):
        select_quaternary_two_banks([first], [good, tuple((e + 1) % 4 for e in good)], [])
    with pytest.raises(ValueError, match="to the prefix"):
        select_quaternary_two_banks([first], [first], [])
    with pytest.raises(ValueError, match="prefix width"):
        select_quaternary_two_banks([first], [], [(0,)])
    with pytest.raises(ValueError, match="dephased"):
        select_quaternary_two_banks([good], [], [])
