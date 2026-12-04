import itertools

import numpy as np
import pytest


MODULUS = 2**8


def polynomial(order, exponents):
    coefficients = np.zeros(order, dtype=np.int64)
    for exponent in exponents:
        coefficients[exponent % order] += 1
    return coefficients


def product(left, right):
    """Ordinary convolution, folded modulo x^q - 1."""
    result = np.convolve(left % MODULUS, right % MODULUS)
    order = len(left)
    result[:order - 1] += result[order:]
    return result[:order] % MODULUS


def star(word):
    return np.roll(word[::-1], 1)


def gram(words):
    """Compute each periodic autocorrelation directly from the entries."""
    return np.array([
        sum(word @ np.roll(word, lag) for word in words)
        for lag in range(len(words[0]))
    ]) % MODULUS


def dyadic_vector(order, length):
    one = polynomial(order, [0])
    target = polynomial(order, range(length))
    # After cancelling 1+x, b=(x+x^3+...+x^(m-2))/J_m in F_2[C_q].
    b = polynomial(order, range(1, length - 1, 2)) % 2
    for _ in range(order - 1):
        b = product(b, target) % 2  # J_m^q = 1 by Frobenius
    assert np.array_equal(b, star(b))
    a = (one + b) % 2
    t = (((1 - length) // 2) * one + product(a, b)) % 2
    words = [t, (t + a) % 2, t, (t + b) % 2]
    assert np.array_equal(sum(words) % 2, one)
    elementary = sum(product(i, j) for i, j in itertools.combinations(words, 2))
    assert not np.any((elementary - ((1 - length) // 2) * one) % 2)

    for precision in (4, 8, 16, 32, 64, 128):
        error = length * one - gram(words)
        assert not np.any(error % precision)
        digit = (error // precision) % 2
        for j in (1, 3):
            words[j] = (words[j] + (precision // 2) * digit) % MODULUS
    assert all(np.array_equal(w, star(w)) for w in words)
    shifted = [*words[:2], *(np.roll(w, length) for w in words[2:])]
    assert not np.any((gram(shifted) - length * one) % MODULUS)
    assert not np.any((sum(shifted) - target) % 2)
    return shifted


@pytest.mark.parametrize("order", (1, 2, 4, 8, 16))
def test_pure_dyadic_norm_and_parity(order):
    for length in range(1, 4 * order + 2, 2):
        dyadic_vector(order, length)


@pytest.mark.parametrize("odd,dyadic,length", (
    (3, 4, 9), (3, 4, 18), (5, 2, 15), (7, 4, 21), (7, 4, 28),
))
def test_mixed_idempotents_and_norm(odd, dyadic, length):
    order = odd * dyadic
    one = polynomial(order, [0])
    target = polynomial(order, range(length))
    trivial = (pow(odd, -1, MODULUS) * polynomial(order, range(0, order, dyadic))) % MODULUS
    other = (one - trivial) % MODULUS
    assert np.array_equal(product(trivial, trivial), trivial)
    assert not np.any(product(trivial, other))

    half = polynomial(order, (j * dyadic for j in range(1, (odd + 1) // 2)))
    v = -product(other, half)
    assert np.array_equal((v + star(v)) % MODULUS, other)
    reduced_target = product(other, target)
    b = product(v, length * other + product(reduced_target, star(reduced_target)))
    words = [reduced_target, other, b, (other + b) % MODULUS]
    assert not np.any((sum(words) - reduced_target) % 2)
    for precision in (2, 4, 8, 16, 32, 64, 128):
        error = length * other - gram(words)
        assert not np.any(error % precision)
        digit = (error // precision) % 2
        correction = product(v, digit)
        words[1] = (words[1] + precision * correction) % MODULUS
    assert all(np.array_equal(w, product(other, w)) for w in words)
    assert not np.any((gram(words) - length * other) % MODULUS)

    if length % 2:
        dyadic_words = dyadic_vector(dyadic, length)
        lifted = [product(trivial, np.pad(w, (0, order - dyadic))) for w in dyadic_words]
        full = [(w + u) % MODULUS for w, u in zip(words, lifted)]
        assert not np.any((gram(full) - length * one) % MODULUS)
        assert not np.any((sum(full) - target) % 2)
