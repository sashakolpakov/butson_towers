"""Exact bounded-error decoding of retained rows of a prime Paley matrix."""

from math import isqrt
from operator import index


def _integer(value):
    try:
        return index(value)
    except TypeError as exc:
        raise ValueError("expected exact integer data") from exc


def _integers(values):
    try:
        return tuple(map(_integer, values))
    except TypeError as exc:
        raise ValueError("expected an iterable of exact integers") from exc


def _inputs(prime, retained_labels, targets):
    p = _integer(prime)
    if p < 3 or p % 4 != 3 or any(p % k == 0 for k in range(3, isqrt(p) + 1, 2)):
        raise ValueError("expected a prime congruent to three modulo four")
    labels = _integers(retained_labels)
    scores = _integers(targets)
    if len(labels) != len(scores):
        raise ValueError("each retained label needs one target")
    if len(set(labels)) != len(labels) or any(i < 0 or i > p for i in labels):
        raise ValueError("retained labels must be distinct in the range zero through p")
    return p, labels, scores


def _character(p):
    chi = [-1] * p
    chi[0] = 0
    for i in range(1, (p + 1) // 2):
        chi[i * i % p] = 1
    return chi


def _projected_baseline(p, labels, scores, chi):
    numerators = [0] * (p + 1)
    for i, score in zip(labels, scores):
        if i == p:
            for j in range(p):
                numerators[j] += score
        else:
            for j in range(p):
                numerators[j] += chi[(i - j) % p] * score
            numerators[i] -= score
        numerators[p] += score
    return tuple(1 if value >= 0 else -1 for value in numerators)


def projected_paley_baseline(prime, retained_labels, targets):
    """Return the signs of the retained transpose times the targets, taking +1 at zero.

    Rows may be given in any order. Index p is the all-positive infinity row
    or column. The finite block has entries chi(i-j) minus the diagonal.
    """
    p, labels, scores = _inputs(prime, retained_labels, targets)
    return _projected_baseline(p, labels, scores, _character(p))


# Polynomial coefficients are in increasing order. The zero polynomial is [].
def _trim(coefficients):
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def _evaluate(coefficients, x, p):
    value = 0
    for coefficient in reversed(coefficients):
        value = (value * x + coefficient) % p
    return value


def _divide(dividend, divisor, p):
    remainder = dividend.copy()
    quotient = [0] * max(0, len(remainder) - len(divisor) + 1)
    inverse = pow(divisor[-1], -1, p)
    while len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        scale = remainder[-1] * inverse % p
        quotient[shift] = scale
        for j, value in enumerate(divisor):
            remainder[shift + j] = (remainder[shift + j] - scale * value) % p
        _trim(remainder)
    return quotient, remainder


def _subtract_product(first, factor, second, p):
    size = max(len(first), len(factor) + len(second) - 1)
    result = first + [0] * (size - len(first))
    for i, coefficient in enumerate(factor):
        for j, value in enumerate(second):
            result[i + j] = (result[i + j] - coefficient * value) % p
    return _trim(result)


def _decode_evaluations(samples, degree, errors, p):
    """Solve the Welch–Berlekamp key equation using polynomial Euclid."""
    interpolant = []
    vanishing = [1]
    for point, value in samples:
        difference = (value - _evaluate(interpolant, point, p)) % p
        scale = difference * pow(_evaluate(vanishing, point, p), -1, p) % p
        interpolant.extend([0] * (len(vanishing) - len(interpolant)))
        for j, coefficient in enumerate(vanishing):
            interpolant[j] = (interpolant[j] + scale * coefficient) % p
        vanishing.append(0)
        for j in range(len(vanishing) - 1, 0, -1):
            vanishing[j] = (vanishing[j - 1] - point * vanishing[j]) % p
        vanishing[0] = -point * vanishing[0] % p

    previous, current = vanishing, _trim(interpolant)
    previous_locator, locator = [], [1]
    # Each remainder equals its locator times the interpolant modulo vanishing.
    while len(current) > degree + errors + 1:
        quotient, remainder = _divide(previous, current, p)
        previous, current = current, remainder
        previous_locator, locator = locator, _subtract_product(
            previous_locator, quotient, locator, p
        )
    if not locator or len(locator) > errors + 1:
        return None
    polynomial, remainder = _divide(current, locator, p)
    if remainder or len(polynomial) > degree + 1:
        return None
    return polynomial + [0] * (degree + 1 - len(polynomial))


def _flip_moments(polynomial, baseline, count, p):
    degree = (p - 1) // 2
    powers = [1] * p
    moments = []
    # The coefficient at degree h-k is (-1)^k binom(h,k) times moment k.
    signed_binomial = 1
    for k in range(count):
        known = sum(bit * power for bit, power in zip(baseline, powers))
        moments.append((polynomial[degree - k] * pow(signed_binomial, -1, p) - known) % p)
        signed_binomial = -signed_binomial * (degree - k) * pow(k + 1, -1, p) % p
        powers = [power * j % p for j, power in enumerate(powers)]
    return moments


def _recurrence(moments, p):
    """Berlekamp–Massey, retaining zero roots of the characteristic polynomial."""
    connection = [1] + [0] * len(moments)
    last = connection.copy()
    length, shift, last_discrepancy = 0, 1, 1
    for k, moment in enumerate(moments):
        discrepancy = (moment + sum(connection[j] * moments[k - j]
                                    for j in range(1, length + 1))) % p
        if discrepancy == 0:
            shift += 1
            continue
        before = connection.copy()
        scale = discrepancy * pow(last_discrepancy, -1, p) % p
        for j in range(len(connection) - shift):
            connection[j + shift] = (connection[j + shift] - scale * last[j]) % p
        if 2 * length <= k:
            length = k + 1 - length
            last, last_discrepancy, shift = before, discrepancy, 1
        else:
            shift += 1
    return list(reversed(connection[:length + 1]))


def decode_paley_scores(prime, retained_labels, targets, baseline=None, *,
                        max_changes, max_mismatches=0):
    """Return the unique sign word within both budgets, or None if none exists.

    For p prime and p=3 mod 4, the finite rows and coordinates are indexed
    0 through p-1. The all-positive border is indexed p. Rows can be supplied
    in any order with the scores for the corresponding canonical rows. Undo
    any row orientations before calling. An omitted baseline defaults to the
    signs of the retained transpose times those scores (+1 at a zero).

    If m finite rows are supplied, the certified range is
    2*(max_changes + max_mismatches) < m - (p-1)//2. Both budgets include
    infinity when applicable. Invalid arguments raise ValueError. Working
    storage is linear in p. No full Paley matrix is formed.
    """
    p, labels, scores = _inputs(prime, retained_labels, targets)
    e, t = _integer(max_changes), _integer(max_mismatches)
    degree = (p - 1) // 2
    finite_count = len(labels) - (p in labels)
    if min(e, t) < 0 or 2 * (e + t) >= finite_count - degree:
        raise ValueError("budgets outside the certified decoding radius")
    chi = _character(p)
    if baseline is None:
        baseline = _projected_baseline(p, labels, scores, chi)
    else:
        baseline = _integers(baseline)
        if len(baseline) != p + 1 or any(bit not in (-1, 1) for bit in baseline):
            raise ValueError("expected a sign baseline of length p+1")

    needed = degree + 2 * (e + t) + 1
    samples = [(i, (target + baseline[i]) % p)
               for i, target in zip(labels, scores) if i != p]
    polynomial = _decode_evaluations(samples[:needed], degree, e + t, p)
    if polynomial is None:
        return None
    moments = _flip_moments(polynomial, baseline, 2 * e, p)
    characteristic = _recurrence(moments, p)
    if len(characteristic) > e + 1:
        return None
    flips = [j for j in range(p) if _evaluate(characteristic, j, p) == 0]
    if len(flips) != len(characteristic) - 1:
        return None
    word = list(baseline)
    for j in flips:
        word[j] *= -1

    infinity = (polynomial[0] - sum(chi[-j % p] * word[j] for j in range(p))) % p
    if infinity not in (1, p - 1):
        return None
    word[p] = 1 if infinity == 1 else -1
    if len(flips) + (word[p] != baseline[p]) > e:
        return None

    mismatches = 0
    for i, target in zip(labels, scores):
        if i == p:
            score = sum(word)
        else:
            score = word[p] - word[i] + sum(chi[(i - j) % p] * word[j] for j in range(p))
        mismatches += score != target
        if mismatches > t:
            return None
    return tuple(word)
