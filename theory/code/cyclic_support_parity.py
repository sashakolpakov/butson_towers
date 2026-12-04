"""Binary support parity and sign lifts modulo four on an odd cyclic group.

Bit j denotes site j, and the axis label at that site is 2*A[j] + B[j].
In a sign mask, a set bit denotes a negative entry.
"""

from dataclasses import dataclass
from operator import index

from search.code.large_parity_map import poly_gcd


@dataclass(frozen=True)
class AffineBits:
    particular: int
    basis: tuple[int, ...]

    @property
    def count(self):
        return 1 << len(self.basis)


def _word_mask(m):
    if m < 1 or not m % 2:
        raise ValueError("the cyclic length must be positive and odd")
    return (1 << m) - 1


def _bits(value, mask):
    value = index(value)
    if value < 0 or value & ~mask:
        raise ValueError("the bitset has sites outside the cyclic group")
    return value


def _rotate(value, shift, m, mask):
    shift %= m
    return ((value << shift) & mask) | (value >> (m - shift))


def _affine(m, equations):
    """Eliminate packed binary row masks and back-substitute at the free sites."""
    pivots = {}
    for row, rhs in equations:
        while row:
            pivot = row & -row
            if pivot not in pivots:
                pivots[pivot] = (row, rhs)
                break
            old_row, old_rhs = pivots[pivot]
            row ^= old_row
            rhs ^= old_rhs
        if not row and rhs:
            return None
    descending = sorted(pivots.items(), reverse=True)

    def complete(free, homogeneous):
        result = free
        for pivot, (row, rhs) in descending:
            target = 0 if homogeneous else rhs
            if ((row & result).bit_count() ^ target) & 1:
                result |= pivot
        return result

    basis = tuple(complete(1 << j, True) for j in range(m) if 1 << j not in pivots)
    return AffineBits(complete(0, False), basis)


def support_gcd(m, a):
    """Return gcd(A(z), A(z^{-1}) mod (z^m−1), 1+…+z^{m−1}) as packed bits."""
    m = index(m)
    mask = _word_mask(m)
    a = _bits(a, mask)
    reverse = int(f"{a:0{m}b}"[::-1], 2)
    reciprocal = _rotate(reverse, 1, m, mask)
    return poly_gcd(poly_gcd(a, reciprocal), mask)


def support_fiber(m, a, *, fixed=None):
    """All B with even match counts at every nonzero lag, or None.

    The optional mapping fixed assigns specified sites of B the bit zero or one.
    """
    m = index(m)
    mask = _word_mask(m)
    a = _bits(a, mask)
    equations = []
    if fixed is not None:
        for site, bit in fixed.items():
            site, bit = index(site), index(bit)
            if not 0 <= site < m or bit not in (0, 1):
                raise ValueError("a fixed bit needs a site in the group and a binary value")
            equations.append((1 << site, bit))
    if support_gcd(m, a) != 1:
        return None
    for s in range(1, (m + 1) // 2):
        row = _rotate(a, s, m, mask) ^ _rotate(a, -s, m, mask)
        equations.append((row, 1))
    return _affine(m, equations)


def sign_fiber(m, a, b, *, target_sums=None):
    """All sign masks making every off-zero integer correlation divisible by four.

    Optional four target sums must fit the literal populations. The sign equations
    enforce their residues modulo four. An infeasible system returns None.
    """
    m = index(m)
    mask = _word_mask(m)
    a, b = _bits(a, mask), _bits(b, mask)
    equations = []
    if target_sums is not None:
        targets = tuple(map(index, target_sums))
        if len(targets) != 4:
            raise ValueError("expected four signed coordinate sums in label order")
        colors = (mask ^ (a | b), b & ~a, a & ~b, a & b)
        for color, target in zip(colors, targets, strict=True):
            population = color.bit_count()
            if abs(target) > population or (population - target) % 2:
                return None
            equations.append((color, ((population - target) // 2) % 2))
    for s in range(1, (m + 1) // 2):
        changed = (a ^ _rotate(a, -s, m, mask)) | (b ^ _rotate(b, -s, m, mask))
        matching = mask ^ changed
        count = matching.bit_count()
        if count % 2:
            return None
        endpoints = matching ^ _rotate(matching, s, m, mask)
        equations.append((endpoints, (count // 2) % 2))
    return _affine(m, equations)
