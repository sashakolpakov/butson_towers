"""Literal cyclic checks of the prime-characteristic coefficient criterion."""

from itertools import combinations, combinations_with_replacement, product
from math import comb


def correlation(word, lag):
    return sum(a*word[(i+lag) % len(word)] for i, a in enumerate(word))


def coefficients(word, d, p):
    return tuple(sum(a*comb(i, j) for i, a in enumerate(word)) % p
                 for j in range(d+1))


def test_full_and_sparse_norm_criteria_at_five():
    p = 5
    profiles = {(sum(word), tuple(correlation(word, t) for t in range(p)))
                for word in product((-1, 1), repeat=p)}
    exact = set()
    singular = set()
    for quartet in combinations_with_replacement(sorted(profiles), 4):
        margins, correlations = zip(*quartet)
        defect = tuple(map(sum, zip(*correlations)))
        flat = not any(defect[1:])
        if all(a % p == 0 for a in defect):
            (exact if flat else singular).add(tuple(sorted(map(abs, margins))))
        if sum(a*a for a in margins) != 4*p:
            continue
        active_pairs = sum(a != 0 for a in defect[1:(p+1)//2])
        jet = coefficients(defect, p-1, p)
        for d in range(p):
            if not any(jet[:d+1]) and active_pairs <= d//2+1:
                assert flat
    assert exact == {(1, 1, 3, 3)}
    assert singular == {(5, 5, 5, 5)}


def test_second_coefficients_at_fixed_integer_margins():
    p = 17
    quartet = []
    for s in (7, 3, 3, 1):
        # For each negative set, the linear and quadratic binomial
        # coefficients of the sign word equal minus twice its set sums.
        choices = {}
        for negative in combinations(range(p), (p-s)//2):
            key = (-2*sum(negative) % p,
                   -2*sum(comb(x, 2) for x in negative) % p)
            choices.setdefault(key, negative)
        assert len(choices) == p*p
        negative = set(choices[0, 0])
        word = tuple(-1 if x in negative else 1 for x in range(p))
        assert sum(word) == s
        assert coefficients(word, 2, p) == (s, 0, 0)
        quartet.append(word)
    defect = tuple(sum(correlation(word, t) for word in quartet) for t in range(p))
    assert sum(defect) == defect[0] == 4*p
    assert coefficients(defect, 2, p) == (0, 0, 0)
    assert sum(a != 0 for a in defect[1:(p+1)//2]) > 2
