from itertools import combinations_with_replacement
from math import prod

import pytest

from theory.code import smooth_packet_witnesses as smooth


class FixedBits:
    def __init__(self, value):
        self.value = value
        self.requests = []

    def getrandbits(self, bits):
        assert self.value < 1 << bits
        self.requests.append(bits)
        return self.value


def test_outer_random_trial_groups_a_prime_power_with_a_short_tail():
    value = 1 << 200
    n = 3 * value
    rng = FixedBits(value)
    rows = smooth.find_weak_witness(n, outer=True, rng=rng)
    assert rng.requests == [n.bit_length()] * 2
    assert rows == ((1 << 64, 1 << 64, 1 << 72),) * 3
    assert sum(map(prod, rows)) == n
    for row in rows:
        excess = len(row) - 1 + sum(map(smooth.weak_allowance, row))
        assert excess <= smooth.weak_allowance(n) - 1


@pytest.mark.parametrize("outer", [False, True])
def test_systematic_search_handles_one_and_ignores_unusable_random_draws(outer):
    n = (1 << 300) + 2
    rng = FixedBits(0)
    rows = smooth.find_weak_witness(n, outer=outer, rng=rng)
    assert rows == ((1,), (1,), (1 << 64, 1 << 64, 1 << 64, 1 << 108))
    assert rng.requests == ([n.bit_length()] * 2 if outer else [])


def test_base_range_never_starts_a_search(monkeypatch):
    def unexpected(*args):
        pytest.fail("an elementary base case entered the triple search")

    monkeypatch.setattr(smooth, "_search", unexpected)
    for outer in (False, True):
        for n in (1, 239, (1 << 128) + 1):
            assert smooth.find_weak_witness(n, outer=outer) is None
    with pytest.raises(ValueError):
        smooth.find_weak_witness(0, outer=True)


def test_finite_enumeration_agrees_with_all_small_sums_of_smooth_numbers():
    # With these bit and excess bounds all the 3-smooth summands below 40 fit.
    values = {2**a * 3**b for a in range(6) for b in range(4)} & set(range(1, 40))
    represented = {sum(row) for row in combinations_with_replacement(values, 3)}
    for n in range(1, 40):
        rows = smooth._search(n, prime_bound=3, child_bits=6, allowance=1, rng=None)
        assert (rows is not None) == (n in represented)
        if rows is not None:
            assert sum(map(prod, rows)) == n
            assert all(prod(row) in values for row in rows)
    assert smooth._search(23, prime_bound=2, child_bits=5, allowance=1, rng=None) is None
    assert smooth._search(7, prime_bound=7, child_bits=1, allowance=1, rng=None) is None
    assert smooth._search(7, prime_bound=7, child_bits=7, allowance=0, rng=None) is None


def test_last_prime_factor_must_fit_the_inclusive_cutoff():
    assert smooth._smooth_factors(1, 2) == []
    assert smooth._smooth_factors(2 * 3 * 7 * 7, 7) == [2, 3, 7, 7]
    assert smooth._smooth_factors(2 * 3 * 7, 5) is None
    assert smooth._smooth_factors(49, 5) is None
