"""Find the smooth triples used in the uniform short-interval packet construction."""

from math import isqrt
from random import SystemRandom


def weak_allowance(n):
    """Maximum extra exponent at a positive weak-packet input."""
    if type(n) is not int or n < 1:
        raise ValueError("expected a positive weak-packet target")
    return max(0, (n.bit_length() - 1) // 16 - 2)


def group_factors(factors):
    """Close groups at 2**64 and merge any final short group with its predecessor."""
    if not isinstance(factors, (tuple, list)):
        raise ValueError("each summand needs a list of positive factors")
    groups = []
    current = 1
    for factor in factors:
        if type(factor) is not int or factor < 1:
            raise ValueError("summand factors must be positive integers")
        current *= factor
        if current >= 1 << 64:
            groups.append(current)
            current = 1
    if not groups:
        return (current,)
    groups[-1] *= current
    return tuple(groups)


def _smooth_factors(value, prime_bound):
    """Return prime factors with multiplicity, or None for a nonsmooth value."""
    factors = []
    divisor = 2
    while divisor <= prime_bound and divisor * divisor <= value:
        while value % divisor == 0:
            factors.append(divisor)
            value //= divisor
        divisor = 3 if divisor == 2 else divisor + 2
    if value > prime_bound:
        return None
    if value > 1:
        factors.append(value)
    return factors


def _search(n, prime_bound, child_bits, allowance, rng):
    """Enumerate unordered triples, adding an ordered random trial per step if requested."""
    def witness(u, v):
        w = n - u - v
        if min(u, v, w) < 1:
            return None
        rows = []
        for value in (u, v, w):
            factors = _smooth_factors(value, prime_bound)
            if factors is None:
                return None
            groups = group_factors(factors)
            if any(group.bit_length() > child_bits for group in groups):
                return None
            excess = len(groups) - 1 + sum(weak_allowance(group) for group in groups)
            if excess > allowance - 1:
                return None
            rows.append(groups)
        return tuple(rows)

    bits = n.bit_length()
    for u in range(1, n // 3 + 1):
        for v in range(u, (n - u) // 2 + 1):
            if rng is not None:
                rows = witness(rng.getrandbits(bits), rng.getrandbits(bits))
                if rows is not None:
                    return rows
            rows = witness(u, v)
            if rows is not None:
                return rows
    return None


def find_weak_witness(n, *, outer, rng=None):
    """Return three tuples of factor groups, or None to use the elementary packet.

    Use outer=True at the first split of a weak request from the exact-length
    routine. All its recursive children use outer=False. The outer search
    interleaves uniform random pairs and systematic enumeration. The inner
    search uses a smaller prime bound and enumerates pairs deterministically.
    """
    allowance = weak_allowance(n)
    s = n.bit_length()
    d = (2 * s - 1).bit_length()  # ceiling of log2(2s)
    prime_bits = 1 + isqrt(s * d - 1) if outer else d * d
    child_bits = 130 + prime_bits
    if allowance == 0 or child_bits >= s:
        return None
    if outer and rng is None:
        rng = SystemRandom()
    return _search(n, 1 << prime_bits, child_bits, allowance, rng if outer else None)
