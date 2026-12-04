"""Implicit odd integer frames for the linear checkerboard multiplier bound."""

from dataclasses import dataclass
from functools import cache
from operator import index

import numpy as np
from sympy import Quaternion, ZZ, factorint, isprime
from sympy.polys.galoistools import gf_pow_mod
from sympy.solvers.diophantine.diophantine import sum_of_four_squares

from search.code.extended_spence_families import cyclic_square_sum
from search.code.paired_od import turyn_rows
from theory.code.symmetric_hadamard_orders import SymmetricOrder, construct, greedy_lengths


def _integer(value):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("expected an integer")
    try:
        return index(value)
    except TypeError as exc:
        raise ValueError("expected an integer") from exc


def _verified_rows(rows):
    signs = np.asarray(rows)
    if (signs.ndim != 2 or signs.shape[0] != 4 or signs.shape[1] % 2 != 1
            or not np.issubdtype(signs.dtype, np.integer) or not np.all((signs == 1) | (signs == -1))):
        raise ValueError("expected four equal odd-length integer sign sequences")
    signs = signs.astype(np.int64)
    r = signs.shape[1]
    if not np.array_equal(signs[:, 1:], signs[:, :0:-1]):
        raise ValueError("Williamson sequences must give symmetric circulants")
    if r <= 1 << 22:
        # The sums of squares of the symmetric circulants are their cyclic Gram.
        expected = np.zeros(r, dtype=np.int64)
        expected[0] = 4 * r
        cyclic_square_sum(signs, expected, 8 * r)
    else:
        # Above the native NTT length limit, each exact dot product still
        # needs only linear memory. The zero-shift identity follows from signs.
        for j in range(1, r // 2 + 1):
            if sum(int(x @ np.roll(x, j)) for x in signs):
                raise ValueError("Williamson cyclic Gram is not scalar")
    return signs


_T = Quaternion(0, 1, 1, 1).product_matrix_left


@cache
def _coarse_block(code, hi, hj):
    q = [1 - 2 * ((code >> i) & 1) for i in range(4)]
    block = Quaternion(*q).product_matrix_right
    if hi == hj == 1:
        block = 3 * block
    elif hi != hj:
        block = _T * block if hi == 3 else block * _T.T
    return tuple(int(x) for x in block)


class WilliamsonMultiplier:
    """Triple specified four-coordinate groups of a verified Williamson source.

    Input sequences generate symmetric circulants using shift (j-i) mod r.
    The result has order 4(r+2t) and Gram 36r I for t tripled groups.
    Entries are indexed by group, copy, then quaternion coordinate.
    """

    def __init__(self, rows, tripled_groups, *, quaternion=None):
        signs = _verified_rows(rows)
        self.width = signs.shape[1]
        triples = tuple(_integer(i) for i in tripled_groups)
        if len(set(triples)) != len(triples) or any(not 0 <= i < self.width for i in triples):
            raise ValueError("tripled groups must be distinct zero-based source indices")
        self.tripled_groups = frozenset(triples)
        self._groups = tuple(i for i in range(self.width)
                             for _ in range(3 if i in self.tripled_groups else 1))
        self._codes = tuple(sum(int(x < 0) << j for j, x in enumerate(col)) for col in signs.T)
        if quaternion is None:
            quaternion = sum_of_four_squares(self.width)
        self.quaternion = tuple(_integer(x) for x in quaternion)
        if len(self.quaternion) != 4 or sum(x*x for x in self.quaternion) != self.width:
            raise ValueError("the integral quaternion must have norm r")
        self._local = tuple(int(x) for x in Quaternion(*self.quaternion).product_matrix_right)
        self.order = 4 * len(self._groups)
        self.multiplier = 9 * self.width

    def entry(self, row, col):
        row, col = _integer(row), _integer(col)
        if not (0 <= row < self.order and 0 <= col < self.order):
            raise ValueError("entry indices must be zero-based and below the order")
        a, u = divmod(row, 4)
        b, v = divmod(col, 4)
        i, j = self._groups[a], self._groups[b]
        hi = 3 if i in self.tripled_groups else 1
        hj = 3 if j in self.tripled_groups else 1
        code = self._codes[(j - i) % self.width]
        pos = 4*u + v
        value = _coarse_block(code, hi, hj)[pos]
        if i == j and hi == 3:
            value += (4 if a == b else -2) * self._local[pos]
        return value


def _prime_starter(q):
    # Scan the quadratic field in a deterministic order. Its multiplicative
    # group is cyclic, and no element of its prime subfield can generate it.
    d = next(a for a in range(2, q) if pow(a, (q - 1) // 2, q) == q - 1)
    polynomial = [1, 0, q - d]
    exponents = tuple((q*q - 1) // p for p in factorint(q*q - 1))
    for b in range(1, q):
        for a in range(q):
            if all(gf_pow_mod([b, a], e, polynomial, q, ZZ) != [1] for e in exponents):
                rows, _ = turyn_rows(q, (a, b), d)
                return rows
    raise ArithmeticError("the quadratic field has no primitive generator")


@dataclass(frozen=True)
class LinearMultiplier:
    core: WilliamsonMultiplier | SymmetricOrder
    copies: int = 1

    @property
    def order(self):
        return self.copies * self.core.order

    @property
    def multiplier(self):
        if isinstance(self.core, WilliamsonMultiplier):
            return self.copies * self.core.multiplier
        return self.order // 4

    def entry(self, row, col):
        row, col = _integer(row), _integer(col)
        if not (0 <= row < self.order and 0 <= col < self.order):
            raise ValueError("entry indices must be zero-based and below the order")
        x, i = divmod(row, self.core.order)
        y, j = divmod(col, self.core.order)
        sign = -1 if (x & y).bit_count() % 2 else 1
        return sign * self.core.entry(i, j)


def linear_multiplier(m):
    """Construct the uniform theorem's entry recipe at order n=4m."""
    m = _integer(m)
    if m < 1:
        raise ValueError("m must be positive")
    copies = m & -m
    odd = m // copies
    exponent = copies.bit_length() + 1  # 4m = 2**exponent * odd
    if odd == 1 or exponent >= 16 * len(greedy_lengths((odd - 1) // 2)) + 1:
        return LinearMultiplier(construct(odd, exponent))

    # Least prime 1 mod 4 with 3(q+1)/2 >= odd. The width-one seed also
    # covers the small odd part three without a field construction.
    if odd == 3:
        rows = np.ones((4, 1), dtype=np.int64)
    else:
        q = max(5, (2 * odd + 2) // 3 - 1)
        q += (1 - q) % 4
        while not isprime(q):
            q += 4
        rows = _prime_starter(q)
    r = rows.shape[1]
    if r > odd:
        raise ValueError("no admissible Turyn prime in the target interval")
    return LinearMultiplier(WilliamsonMultiplier(rows, range((odd - r) // 2)), copies)
