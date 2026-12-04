"""Finite local norm completions of binary words in (Z/q)[C_m], with g3=1."""

from math import isqrt
from operator import index

from .cyclic_rational_norm_completion import periodic_gram


def _inputs(sigma, tau, g2, exponent):
    sigma, tau = tuple(map(index, sigma)), tuple(map(index, tau))
    g2, exponent = index(g2), index(exponent)
    m = len(sigma)
    if m < 1 or not m % 2 or len(tau) != m:
        raise ValueError("the two words need the same positive odd length")
    if any(v not in (-1, 1) for w in (sigma, tau) for v in w):
        raise ValueError("the two input words must have sign coefficients")
    if sum(sigma) ** 2 + sum(tau) ** 2 + g2 ** 2 + 1 != 4 * m:
        raise ValueError("the four augmentations must have squared norm 4m")
    if exponent < 1:
        raise ValueError("the precision exponent must be positive")
    return sigma, tau, g2, exponent


def _product(left, right, modulus):
    m = len(left)
    result = [0] * m
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[(i + j) % m] += a * b
    return tuple(v % modulus for v in result)


def _star(word):
    return (word[0], *reversed(word[1:]))


def _norm(word, modulus):
    return _product(word, _star(word), modulus)


def odd_local_completion(sigma, tau, g2, prime, exponent):
    """Return C,D modulo prime**exponent when m is a positive power of this odd prime."""
    sigma, tau, g2, exponent = _inputs(sigma, tau, g2, exponent)
    m, prime = len(sigma), index(prime)
    if prime < 3 or not prime % 2 or any(prime % d == 0 for d in range(3, isqrt(prime) + 1, 2)):
        raise ValueError("expected an odd prime")
    remaining = m
    while remaining % prime == 0:
        remaining //= prime
    if remaining != 1 or m == 1:
        raise ValueError("the cycle length must be a positive power of the given prime")
    modulus = prime ** exponent
    one = (1,) + (0,) * (m - 1)
    first, second = _norm(sigma, modulus), _norm(tau, modulus)
    radicand = tuple(((4 * m - g2 ** 2) * unit - a - b) % modulus
                     for unit, a, b in zip(one, first, second, strict=True))
    # For the augmentation ideal I, I^m is contained in (prime), so I^(m*k)=0.
    # Newton's inverse-square-root step squares the ideal containing 1-r*v^2.
    v = one
    half = pow(2, -1, modulus)
    for _ in range((m * exponent - 1).bit_length()):
        rv2 = _product(radicand, _product(v, v, modulus), modulus)
        if rv2 == one:
            break
        correction = tuple(half * (3 * unit - a) % modulus for unit, a in zip(one, rv2))
        v = _product(v, correction, modulus)
    d = _product(radicand, v, modulus)
    if d != _star(d) or sum(d) % modulus != 1 or _product(d, d, modulus) != radicand:
        raise ArithmeticError("the lifted augmentation-one square root failed")
    c = (g2 % modulus,) + (0,) * (m - 1)
    return c, d


def dyadic_local_completion(sigma, tau, g2, exponent):
    """Return two words with odd coefficients modulo 2**exponent at any odd length."""
    sigma, tau, g2, exponent = _inputs(sigma, tau, g2, exponent)
    m, modulus = len(sigma), 1 << exponent
    one = (1,) + (0,) * (m - 1)
    inv_m = pow(m, -1, modulus)

    def project(word):
        # Multiply by P=1-J/m to project onto the augmentation-zero direct factor.
        mean = sum(word) * inv_m % modulus
        return tuple((a - mean) % modulus for a in word)

    unit = project(one)
    s = tuple((1 - a) // 2 for a in sigma)
    t = tuple((1 - a) // 2 for a in tau)
    h = project(tuple(m * e - x - y for e, x, y in
                      zip(one, _norm(s, modulus), _norm(t, modulus), strict=True)))
    u = unit
    # In characteristic two, squaring doubles cyclic exponents. Thus the
    # coefficient of the square root at j is the input coefficient at 2j.
    v = project(tuple((h[(2 * j) % m] - unit[(2 * j) % m]) % 2 for j in range(m)))
    v_norm = _norm(v, modulus)
    for j in range(1, exponent):
        bit = 1 << j
        error = [(x - y - z) % modulus for x, y, z in zip(h, _norm(u, modulus), v_norm)]
        if any(a % bit for a in error):
            raise ArithmeticError("lost dyadic precision before the next correction")
        # The normalized error has zero augmentation and is invariant under star.
        # In characteristic two its constant is zero; choose one of each inverse pair.
        if error[0] & bit:
            raise ArithmeticError("the trace correction has a nonzero constant term")
        half = [int(1 <= i <= m // 2 and bool(a & bit)) for i, a in enumerate(error)]
        change = project(half)
        u = tuple((x + bit * y) % modulus for x, y in zip(u, change))
    if any((x - y - z) % modulus for x, y, z in zip(h, _norm(u, modulus), v_norm)):
        raise ArithmeticError("the dyadic norm sum failed in the augmentation-zero factor")
    return (tuple((g2 * inv_m + 2 * x) % modulus for x in u),
            tuple((inv_m + 2 * y) % modulus for y in v))


def verify_local(sigma, tau, c, d, g2, modulus):
    """Independently recompute cyclic correlations and both augmentations modulo q."""
    m = len(sigma)
    if any(len(w) != m for w in (tau, c, d)):
        return False
    if any(type(x) is not int or not 0 <= x < modulus for w in (c, d) for x in w):
        return False
    if (sum(c) - g2) % modulus or (sum(d) - 1) % modulus:
        return False
    return all((v - 4 * m * (s == 0)) % modulus == 0
               for s, v in enumerate(periodic_gram((sigma, tau, c, d))))


# Each entry records an odd ramified prime when the cycle is its power.
CONTROLS = (
    (3, 3, "+-+++++-+", "-+-+--++-"),
    (5, -3, "+-++--+-++-++++++++--+++-", "+-+-+--+-----+++--+-++-+-"),
    (3, 5, "++-+-++--++++--+-+-+++++-++", "--++-+++--++++--+--+-++--+-"),
    (None, -1, "----+-++--+----", "++-++++--+-+--+"),
)


def replay():
    for prime, g2, first, second in CONTROLS:
        sigma, tau = (tuple(1 if x == "+" else -1 for x in w) for w in (first, second))
        if prime is not None:
            c, d = odd_local_completion(sigma, tau, g2, prime, 5)
            if not verify_local(sigma, tau, c, d, g2, prime ** 5):
                raise ArithmeticError("the independent odd-prime replay failed")
            print(f"C_{len(sigma)} mod {prime}^5: Gram and augmentations ({g2}, 1) verified")
        c, d = dyadic_local_completion(sigma, tau, g2, 8)
        if not verify_local(sigma, tau, c, d, g2, 256) or not all(x % 2 for w in (c, d) for x in w):
            raise ArithmeticError("the independent dyadic replay failed")
        print(f"C_{len(sigma)} mod 2^8: odd coefficients, Gram and augmentations ({g2}, 1) verified")


if __name__ == "__main__":
    replay()
