from fractions import Fraction
from itertools import combinations

import pytest

from theory.code.paired_yang_product import goethals_seidel_rows
from theory.code.cyclic_lag_switches import (
    Switch, apply_switch, background_walk, composite_replay, coordinate_sums,
    correlations, four_sums, generate, round_background, zero_targets,
)


# Upper and lower case give the positive and negative signs of each axis.
COMPOSITE_WORD = (
    "aCDAaAAaAaAaaaaaAaAbabCAAaaADaAaAAaADabaAaBCaaAAAAaBaAA"
    "AAAAABBACaaAaAcaaAAbAbAaaaAaAAAaaABaBaaAaCaaAAAcaBbAAAA"
    "AaAabaaAaAaacbaAABADAaAAAAADaaAAAcBABaaaaaaAAAAAaAAAaDC"
)


def decode_word():
    return [("ABCD".index(c.upper()), 1 if c.isupper() else -1) for c in COMPOSITE_WORD]


def grouped_support(word):
    return {i for i, (axis, _) in enumerate(word) if axis in (1, 2)}


def direct(word, lag):
    # Sum ordinary binary products on each separate ternary axis.
    total = 0
    for axis in range(4):
        values = [s if a == axis else 0 for a, s in word]
        total += sum(v * values[(j + lag) % len(word)] for j, v in enumerate(values))
    return total


def test_generator_and_every_planted_move_against_literal_composite_word():
    word = decode_word()
    generated, bank = generate(165, (3, 5), 1, seed=153, totals=(11, 2, 2, 6),
                               isolated_fillers=False)
    assert generated == word
    assert {(b.lag, b.unit) for b in bank} == {(3, 1), (3, -1), (5, 1), (5, -1)}
    grouped = grouped_support(word)
    assert grouped == {-j % 165 for j in grouped}
    for move in bank:
        changed = list(word)
        apply_switch(changed, (3, 5), move)
        assert coordinate_sums(changed) == (11, 2, 2, 6)
        assert grouped_support(changed) == grouped
        for s in (3, 5, -3, -5):
            assert direct(changed, s) - direct(word, s) == (move.unit if abs(s) == move.lag else 0)


def test_two_signed_units_cancel_opposite_residuals_without_retry():
    word = decode_word()
    moves = (Switch(3, -1, 19, 51), Switch(5, 1, 91, 144))
    assert [direct(word, t) for t in (3, 5)] == [1, -1]
    result, chosen = zero_targets(word, iter(moves), (3, 5))
    assert chosen == moves
    assert [direct(result, t) for t in (3, 5)] == [0, 0]
    assert sum(r*r for r in coordinate_sums(result)) == len(word)
    assert direct(result, 1) == 3
    assert composite_replay()["after"] == {3: 0, 5: 0}


def test_full_sign_square_on_the_repaired_composite_word():
    m = 165
    moves = (Switch(3, -1, 19, 51), Switch(5, 1, 91, 144))
    word, _ = zero_targets(decode_word(), moves, (3, 5))
    walsh = ((1, 1, 1, 1), (1, -1, 1, -1),
             (1, 1, -1, -1), (1, -1, -1, 1))
    channels = tuple(tuple(sign * row[axis] for axis, sign in word) for row in walsh)
    rows = goethals_seidel_rows((m,), channels)
    lags = tuple(direct(word, t) for t in range(m))
    assert len(rows) == 4 * m
    for i, j in combinations(range(len(rows)), 2):
        expected = 4 * lags[(j-i) % m] if i // m == j // m else 0
        assert 4 * m - 2 * (rows[i] ^ rows[j]).bit_count() == expected


def test_reports_wrong_geometry_and_insufficient_budget():
    word = decode_word()
    move = Switch(3, -1, 19, 51)
    word[19 - 3] = (3, 1)
    with pytest.raises(ValueError, match="rare axis"):
        apply_switch(word, (3, 5), move)
    with pytest.raises(ValueError, match="lag 3 needs"):
        zero_targets(decode_word(), (), (3, 5))
    with pytest.raises(ValueError, match="insufficient space"):
        generate(15, (1, 2), 2)


def test_arithmetic_and_background_for_both_odd_residue_classes():
    for m in range(1, 400, 2):
        a, b, c, d = four_sums(m)
        assert a*a + b*b + c*c + d*d == m
        assert a % 2 == 1 and (b + c) % 2 == d % 2 == 0
    for m in (243, 245):
        word, bank = generate(m, (1, 4), 1, seed=13)
        assert coordinate_sums(word) == four_sums(m)
        grouped = grouped_support(word)
        assert grouped == {-i % m for i in grouped}
        assert len(bank) == 4
        assert correlations(word, (1, 4)) == {s: direct(word, s) for s in (1, 4)}


def test_fractional_background_preserves_two_forms_then_restores_the_integer_sum():
    m = 35
    lags = (2, 5)
    sites = set(range(m)) - {0, 2, 6, 9, 17, 23, 26, 32, 34}
    limit = (2 * len(lags) + 1) * (len(lags) + 1)
    assert len(sites) == 26 > limit == 15

    # Independently form unordered edges, rather than using the directed
    # neighbour sums from the nullspace calculation.
    edges = {t: [(a, b) for a, b in combinations(sorted(sites), 2)
                 if (b - a) % m in (t, m - t)] for t in lags}

    def forms(weights):
        return tuple(sum(weights[a] * weights[b] for a, b in edges[t]) for t in lags)

    target = 4
    initial = (Fraction(76, 169), Fraction(72, 169))
    states = list(background_walk(m, sites, lags, target))
    assert set(states[0].values()) == {Fraction(2, 13)}
    assert any(sum(a[i] != b[i] for i in sites) >= 3 for a, b in zip(states, states[1:]))
    for weights in states:
        assert weights.keys() == sites
        assert all(isinstance(v, Fraction) and abs(v) <= 1 for v in weights.values())
        assert sum(weights.values()) == target
        assert forms(weights) == initial
    for before, after in zip(states, states[1:]):
        changed = {i for i in sites if before[i] != after[i]}
        assert changed and all(abs(before[i]) < 1 for i in changed)
        assert any(abs(after[i]) == 1 for i in changed)
        assert all(not ({a, b} <= changed) for t in lags for a, b in edges[t])

    last = states[-1]
    assert sum(abs(v) < 1 for v in last.values()) <= limit
    raw, restored = round_background(last, target, seed=1)
    assert set(raw.values()) == set(restored.values()) == {-1, 1}
    assert sum(raw.values()) == 2 and sum(restored.values()) == target
    changed = {i for i in sites if raw[i] != restored[i]}
    assert len(changed) == abs(sum(raw.values()) - target) // 2
    assert all(last[i] == raw[i] == restored[i] for i in sites if abs(last[i]) == 1)
    assert all(abs(p - q) <= 4 * len(changed) for p, q in zip(forms(raw), forms(restored)))
    assert forms(restored) == (1, 0)


def test_even_composite_half_turn_has_weight_two_and_an_independent_nonunit_lag():
    m = 170
    lags = (5, 85)
    sums = (-11, -6, 2, -3)
    word, bank = generate(m, lags, 2, seed=25, totals=sums)
    assert coordinate_sums(word) == sums
    assert sum(r * r for r in sums) == m
    assert {t: direct(word, t) for t in lags} == {5: 2, 85: -4}
    grouped = grouped_support(word)
    assert grouped == {-i % m for i in grouped}

    # Independently count the undirected rare-to-rare edges. Independent
    # fillers contribute none, even when the displacement is its own negative.
    rare = {j for j, (axis, _) in enumerate(word) if axis}
    wanted = set()
    for move in bank:
        u, y, _, nu, ny, _ = move.sites(m)
        wanted.update((frozenset((u, y)), frozenset((nu, ny))))
        changed = list(word)
        apply_switch(changed, lags, move)
        delta = [direct(changed, t) - direct(word, t) for t in lags]
        assert delta == ([move.unit, 0] if move.lag == 5 else [0, 2 * move.unit])
    actual = {frozenset((a, b)) for a, b in combinations(rare, 2)
              if (a - b) % m in (5, m - 5, 85)}
    assert actual == wanted

    adjusted, chosen = zero_targets(word, bank, lags)
    assert [(b.lag, b.unit) for b in chosen] == [(5, -1), (5, -1), (85, 1), (85, 1)]
    assert coordinate_sums(adjusted) == sums
    assert grouped_support(adjusted) == grouped
    assert [direct(adjusted, t) for t in (5, 85, 1)] == [0, 0, -7]
    assert composite_replay(even=True)["before"] == {5: 2, 85: -4}


def test_signed_targets_and_all_positive_integer_lengths():
    for m in range(1, 601):
        a, b, c, d = four_sums(m)
        assert a * a + b * b + c * c + d * d == m
        assert b % 2 == c % 2
    for m, roots in ((165, (-6, 2, 2, -11)), (243, (-4, 11, -9, -5))):
        word, _ = generate(m, (3, 5), 1, seed=17, totals=roots)
        assert coordinate_sums(word) == roots
        assert grouped_support(word) == {-j % m for j in grouped_support(word)}
    with pytest.raises(ValueError, match="same parity"):
        generate(165, (1,), 0, totals=(-6, -11, 2, -2))


def test_fractional_half_turn_counts_both_orientations():
    m = 32
    sites = set(range(m)) - {1, 4, 9, 14, 18, 25}
    lags = (3, 16)
    states = list(background_walk(m, sites, lags, -4))
    assert len(states) > 1
    for lag in lags:
        directed = [(j, (j + lag) % m) for j in sites if (j + lag) % m in sites]
        initial = len(directed) * Fraction(-4, len(sites))**2
        for state in states:
            assert sum(state[i] * state[j] for i, j in directed) == initial
    raw, restored = round_background(states[-1], -4, seed=7)
    assert set(raw.values()) == set(restored.values()) == {-1, 1}
    assert sum(restored.values()) == -4
