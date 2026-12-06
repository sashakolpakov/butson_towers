"""Replay conditional pair risks, terminal heads and failure statuses on a physical frame."""

from fractions import Fraction
from itertools import combinations

import pytest

from theory.code.mixed_conference_sampling import MixedHeadPools
from theory.code.quaternary_pair_resampling import quarter_section, sample_conflict_free
from theory.tests.test_mixed_conference_completion import fixture


def inner(a,b):
    return sum((1,1j,-1,-1j)[(x-y) % 4] for x,y in zip(a,b))


def test_real_lists_pin_and_conditional_probability_certificate():
    frame = fixture()[0]
    sampler = MixedHeadPools(frame)
    assert sampler.empty_heads == () and list(map(len,sampler.domains)) == [2]*8
    for i,j in combinations(range(8),2):
        a,b = sampler.domains[i], sampler.domains[j]
        bad = sum(inner(sampler.rows[p],sampler.rows[q]) != 0 for p in a for q in b)
        assert sampler.pair_probabilities[i][j] == Fraction(bad,len(a)*len(b))
    assert sampler.quarter_certificate(pin_one=False) is None
    assert sampler.sample_square(pin_one=False) is None
    cert,redraws,square = sampler.sample_square(seed=83)
    assert cert.fixed_position is not None and cert.positions == tuple(range(8))
    assert cert.expected_redraws_bound == 0 and redraws == 0
    assert all(len(domain)==1 for domain in cert.domains)
    assert square[:6] == frame.native_rows and tuple(row[:6] for row in square[6:]) == frame.head_lines
    assert all(not inner(a,b) for a,b in combinations(square,2))


@pytest.mark.parametrize("omitted", [(1,), (7,0), (6,1,4)])
def test_unmaterialized_heads_are_recovered_in_physical_order(monkeypatch,omitted):
    frame = fixture()[0]
    original = frame.row_candidates
    calls = []
    def materialize(j):
        calls.append(j)
        assert j not in omitted
        return original(j)
    monkeypatch.setattr(frame,"row_candidates",materialize)
    sampler = MixedHeadPools(frame,omit=omitted)
    assert calls == [j for j in range(8) if j not in omitted]
    assert sampler.empty_heads == ()
    assert all(sampler.pair_probabilities[j][j] is None for j in omitted)
    cert,redraws,square = sampler.sample_square(seed=808)
    assert set(cert.positions) == set(range(8))-set(omitted)
    assert redraws == 0
    assert square[:6] == frame.native_rows and tuple(row[:6] for row in square[6:]) == frame.head_lines
    assert all(not inner(a,b) for a,b in combinations(square,2))


def test_empty_list_excludes_square_but_a_failed_test_on_nonempty_lists_does_not():
    frame = fixture(perturb=True)[0]
    sampler = MixedHeadPools(frame,omit=(1,2,3))
    assert sampler.empty_heads == (0,4,5,6,7)
    assert sampler.quarter_certificate() is None and sampler.sample_square() is None
    for omit in ((0,1,2,3), (5,5), (-1,), (9,)):
        with pytest.raises(ValueError,match="omit"):
            MixedHeadPools(frame,omit=omit)


def test_exact_quarter_and_positive_redraw_with_reproducible_seed():
    domains = ((0,1,2,3), (0,1,2,3), (4,), (5,))
    def conflict(x,y):
        return x==y==0
    def risk(a,b):
        return Fraction(sum(conflict(x,y) for x in a for y in b),len(a)*len(b))
    kept,section,costs = quarter_section(domains,risk)
    assert kept == (0,1,2,3) and costs == (Fraction(1,16),Fraction(1,16),0,0)
    chosen,count = sample_conflict_free(section,conflict,seed=2)
    assert count == 1 and not any(conflict(a,b) for a,b in combinations(chosen,2))
