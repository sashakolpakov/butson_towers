import itertools
import random

import pytest

from theory.code.paley_score_decoder import decode_paley_scores, projected_paley_baseline


def paley_entry(p, i, j):
    if i == p or j == p:
        return 1
    if i == j:
        return -1
    return 1 if pow((i - j) % p, (p - 1) // 2, p) == 1 else -1


def scores(p, labels, word):
    return [sum(paley_entry(p, i, j) * bit for j, bit in enumerate(word)) for i in labels]


def flipped(word, positions):
    result = list(word)
    for i in positions:
        result[i] = -result[i]
    return tuple(result)


@pytest.mark.parametrize("infinity,in_rows", list(itertools.product((-1, 1), (False, True))))
def test_recovers_zero_root_infinity_and_corrupted_retained_score(infinity, in_rows):
    p = 23
    rng = random.Random(39)
    word = tuple(rng.choice((-1, 1)) for _ in range(p)) + (infinity,)
    labels = [i for i in range(p) if i not in (1, 8)]
    if in_rows:
        labels.append(p)
    rng.shuffle(labels)
    targets = scores(p, labels, word)
    targets[labels.index(6)] += 12
    # Two finite flips include the zero field element. The optional border
    # score and the infinity coordinate are distinct parts of the problem.
    baseline = flipped(word, (0, 18, p))
    result = decode_paley_scores(p, labels, targets, baseline, max_changes=3, max_mismatches=1)
    assert result == word


def test_unused_error_budget_and_cancelling_flip_weights():
    p = 31
    labels = list(range(1, p + 1))  # omit the zero row, retain the zero coordinate
    word = tuple(1 if j % 2 else -1 for j in range(p + 1))
    baseline = flipped(word, (0, 5))
    assert decode_paley_scores(p, labels, scores(p, labels, word), baseline,
                               max_changes=4, max_mismatches=2) == word
    assert decode_paley_scores(p, labels, scores(p, labels, word), word,
                               max_changes=4, max_mismatches=2) == word


def test_corrupted_infinity_and_field_invisible_integer_error():
    p = 19
    labels = list(range(p + 1))
    word = tuple([-1] * (p + 1))
    target = scores(p, labels, word)
    target[0] += 2 * p
    target[p] += 2
    assert decode_paley_scores(p, labels, target, word, max_changes=0, max_mismatches=2) == word
    assert decode_paley_scores(p, labels, target, word, max_changes=0, max_mismatches=1) is None


def test_projected_baseline_matches_transpose_and_default_path():
    p = 11
    labels = [2, 0, p, 5]
    target = [5, -3, 0, 2]
    expected = tuple(1 if sum(y * paley_entry(p, i, j) for i, y in zip(labels, target)) >= 0
                     else -1 for j in range(p + 1))
    assert projected_paley_baseline(p, labels, target) == expected
    assert projected_paley_baseline(p, [], []) == (1,) * (p + 1)
    word = tuple(1 if j in (0, 7, p) else -1 for j in range(p + 1))
    labels = list(reversed(range(p + 1)))
    assert decode_paley_scores(p, labels, scores(p, labels, word), max_changes=0) == word


def test_exhaustive_comparison_on_small_field():
    p = 7
    labels = (5, 1, p, 2, 4, 0, 6, 3)
    words = list(itertools.product((-1, 1), repeat=p + 1))
    rows = [scores(p, labels, word) for word in words]
    rng = random.Random(744)
    for iteration in range(72):
        e, t = ((0, 1), (1, 0), (0, 0))[iteration % 3]
        reference = rng.randrange(len(words))
        baseline = flipped(words[reference], rng.sample(range(p + 1), rng.randrange(3)))
        target = rows[reference].copy()
        for i in rng.sample(range(len(labels)), rng.randrange(3)):
            target[i] += rng.choice((2, 7, -4))
        feasible = [word for word, row in zip(words, rows)
                    if sum(bit != start for bit, start in zip(word, baseline)) <= e
                    and sum(x != y for x, y in zip(row, target)) <= t]
        assert len(feasible) <= 1
        assert decode_paley_scores(p, labels, target, baseline,
                                   max_changes=e, max_mismatches=t) == next(iter(feasible), None)


def test_detection_instead_of_guessing_a_second_word():
    p = 11
    word = tuple([1] * (p + 1))
    labels = list(range(p + 1))
    target = scores(p, labels, word)
    assert decode_paley_scores(p, labels, target, flipped(word, (1, p)),
                               max_changes=1) is None
    assert decode_paley_scores(p, labels, [1] * (p + 1), word,
                               max_changes=1, max_mismatches=1) is None


@pytest.mark.parametrize("p,labels,target,baseline,e,t,match", [
    (15, [1], [1], None, 0, 0, "prime"),
    (13, [1], [1], None, 0, 0, "prime"),
    (7, [0, 0], [1, 1], None, 0, 0, "distinct"),
    (7, [8], [1], None, 0, 0, "range"),
    (7, [0], [], None, 0, 0, "one target"),
    (7, list(range(8)), [0.5] * 8, None, 0, 0, "integer"),
    (7, list(range(8)), [0] * 8, [1] * 7, 0, 0, "baseline"),
    (7, list(range(8)), [0] * 8, [1] * 7 + [3], 0, 0, "baseline"),
    (7, list(range(8)), [0] * 8, None, -1, 0, "radius"),
    (7, list(range(8)), [0] * 8, None, 2, 0, "radius"),
])
def test_invalid_inputs(p, labels, target, baseline, e, t, match):
    with pytest.raises(ValueError, match=match):
        decode_paley_scores(p, labels, target, baseline, max_changes=e, max_mismatches=t)
