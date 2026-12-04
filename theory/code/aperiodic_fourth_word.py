"""Recover every fourth binary word completing an aperiodic complementary quadruple."""

from itertools import product
from operator import index

from sympy import Poly, Symbol, ZZ

from .clifford_complementary_kernel import check_complementary


X = Symbol("x")


def fourth_words(triple):
    """Return the sign completions as coefficient tuples, constant coefficient first.

    The final entry is normalized to +1. Distinct reversals up to this global
    sign normalization are retained. An empty tuple means no completion exists.
    """
    words = tuple(tuple(map(index, word)) for word in triple)
    if len(words) != 3 or not words[0] or any(len(w) != len(words[0]) for w in words):
        raise ValueError("expected three sign words of equal positive length")
    if any(a not in (-1, 1) for word in words for a in word):
        raise ValueError("word entries must be signs")
    m = len(words[0])
    if m == 1:
        return ((1,),)
    epsilon = -sum(word[0] * word[-1] for word in words)
    if abs(epsilon) != 1:
        return ()
    # Required correlations of the missing word, without wrapping the endpoints.
    required = [m]
    for s in range(1, m - 1):
        value = -sum(a * b for word in words for a, b in zip(word, word[s:]))
        if abs(value) > m - s:
            return ()
        required.append(value)
    required.append(epsilon)
    coefficients = required[:0:-1] + required
    residual = Poly.from_list([epsilon * a for a in coefficients], X, domain=ZZ)
    _, factorization = residual.factor_list()
    factors = dict(factorization)
    common = Poly(1, X, domain=ZZ)
    choices = []
    seen = set()
    for factor, exponent in factorization:
        if factor in seen:
            continue
        # Its constant coefficient is a unit since the monic residual has constant 1.
        sign = factor.TC()
        mate = Poly.from_list([sign * c for c in reversed(factor.all_coeffs())], X, domain=ZZ)
        if mate == factor:
            if exponent % 2:
                return ()
            common *= factor ** (exponent // 2)
        else:
            if factors.get(mate) != exponent:
                return ()
            choices.append(tuple(factor ** j * mate ** (exponent - j)
                                 for j in range(exponent + 1)))
        seen.update((factor, mate))

    completions = []
    for allocation in product(*choices):
        candidate = common
        for factor in allocation:
            candidate *= factor
        if candidate.degree() != m - 1 or candidate.TC() != epsilon:
            continue
        word = tuple(int(a) for a in reversed(candidate.all_coeffs()))
        if all(a in (-1, 1) for a in word):
            check_complementary((*words, word))
            completions.append(word)
    return tuple(sorted(completions))
