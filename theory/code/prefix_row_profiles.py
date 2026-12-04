"""Count and sample the next oriented sign row of an ordinary orthogonal prefix."""

from bisect import bisect_right
from itertools import accumulate
from math import comb, prod
from random import SystemRandom

import numpy as np
from sympy import Matrix

from .odd_pivot_completion import UnextendibleRows
from .ordinary_prefix_extension import _prefix_matrix
from .partial_sign_absorber import _integer


def _binomials(size):
    weights = [1]
    for k in range(size):
        weights.append(weights[-1] * (size - k) // (k + 1))
    return weights


def _write_subset(word, gauge, columns, positives, ways, rank, rng):
    """Fill a uniformly sampled subset or unrank one in a fixed order."""
    if rng is not None:
        for column in rng.sample(columns, positives):
            word[column] = gauge[column]
        return
    remaining = len(columns)
    for column in columns:
        if not positives:
            break
        include = ways * positives // remaining
        if rank < include:
            word[column] = gauge[column]
            ways = include
            positives -= 1
        else:
            rank -= include
            ways -= include
        remaining -= 1


class PrefixRowSampler:
    """Exact uniform law on further perpendicular sign words with first entry +1.

    Supply 1 through n mutually perpendicular integer sign rows, with 4 | n.
    Independent row and column sign changes are allowed. Returned rows use
    the supplied column coordinates. The first column stays marked even when
    its pattern recurs. The count can be zero for a valid prefix.

    Reuse an instance for repeated draws or deterministic unranking. Counts
    and ranks use Python integers. For j rows, a score table has at most
    (2n+1)**j keys. A free type of size f tries at most f+1 counts per key,
    at O(j) scalar operations per transition. All layers are kept for
    traceback. At the last layer a j-by-j rational inverse determines the
    counts on the independent types, at O(j**2) operations per key. These
    bounds exclude integer bit costs and the initial exact linear algebra.
    The method is polynomial in n for fixed j and can be expensive as j grows.
    """

    def __init__(self, prefix):
        rows = _prefix_matrix(prefix, None)
        height, width = rows.shape
        if not 1 <= height <= width or width % 4:
            raise ValueError("expected 1 through n rows at a positive width divisible by four")
        if not np.array_equal(rows @ rows.T, width * np.eye(height, dtype=np.int64)):
            raise ValueError("the supplied rows must be mutually orthogonal")
        self._last_row = None
        self._count = 0
        if height == width:
            return
        if height == width - 1:
            # nI-P^t P is the rank-one Gram of the remaining oriented word.
            row = -(rows[:, 0] @ rows)
            row[0] += width
            self._last_row = tuple(map(int, row))
            self._count = 1
            return

        self._gauge = tuple(map(int, rows[0, 0] * rows[0]))
        normalized = (rows * rows[:, :1]) * self._gauge
        groups = {}
        for column, pattern in enumerate(normalized[:, 1:].T, start=1):
            groups.setdefault(tuple(map(int, pattern)), []).append(column)

        # Reserve large independent types for the final solve. Deleting the
        # mark leaves rank j: the remaining row Gram is nI - 11^t, with n>j.
        types = sorted(groups, key=lambda t: -len(groups[t]))
        matrix = Matrix(types).T
        pivots = matrix.rref()[1]
        pivot_set = set(pivots)
        self._pivots = [groups[types[i]] for i in pivots]
        inverse, denominator = matrix[:, list(pivots)].to_DM().inv_den()
        inverse = [tuple(map(int, row)) for row in inverse.to_Matrix().tolist()]
        denominator = int(denominator)
        self._free = [(types[i], groups[types[i]], _binomials(len(groups[types[i]])))
                      for i in reversed(range(len(types))) if i not in pivot_set]

        # In positive-count coordinates, 2 * sum(s_a a) equals the full
        # column sum minus twice the positive marked column.
        target = (width // 2 - 1,) + (-1,) * (height - 1)
        lower = [sum(min(0, t[i]) * len(group) for t, group in groups.items())
                 for i in range(height)]
        upper = [sum(max(0, t[i]) * len(group) for t, group in groups.items())
                 for i in range(height)]
        self._layers = [{(0,) * height: 1}]
        for pattern, columns, weights in self._free:
            for i, sign in enumerate(pattern):
                lower[i] -= len(columns) * min(0, sign)
                upper[i] -= len(columns) * max(0, sign)
            next_layer = {}
            for score, ways in self._layers[-1].items():
                # Solve each coordinate's remaining capacity inequality for s.
                first, last = 0, len(columns)
                for i, sign in enumerate(pattern):
                    lo = target[i] - score[i] - upper[i]
                    hi = target[i] - score[i] - lower[i]
                    if sign < 0:
                        lo, hi = -hi, -lo
                    first, last = max(first, lo), min(last, hi)
                for s in range(first, last + 1):
                    key = tuple(x + s * a for x, a in zip(score, pattern))
                    next_layer[key] = next_layer.get(key, 0) + ways * weights[s]
            self._layers.append(next_layer)
            if not next_layer:
                return

        self._ends = []
        masses = []
        for score, ways in self._layers[-1].items():
            residual = tuple(t - x for t, x in zip(target, score))
            counts = []
            for coefficients, columns in zip(inverse, self._pivots):
                numerator = sum(a * x for a, x in zip(coefficients, residual))
                s, remainder = divmod(numerator, denominator)
                if remainder or not 0 <= s <= len(columns):
                    break
                counts.append(s)
            else:
                choices = [(s, comb(len(group), s)) for group, s in zip(self._pivots, counts)]
                weight = prod(ways_in_group for _, ways_in_group in choices)
                self._ends.append((score, choices, weight))
                masses.append(ways * weight)
        self._cumulative = list(accumulate(masses))
        self._count = self._cumulative[-1] if masses else 0

    @property
    def count(self):
        """Number of eligible oriented sign words."""
        return self._count

    def word_at(self, rank):
        """Return the word at a zero-based integer rank in this sampler's order."""
        rank = _integer(rank)
        if not 0 <= rank < self.count:
            raise IndexError("word rank outside the eligible range")
        return self._decode(rank, None)

    def _decode(self, rank, rng):
        if self._last_row is not None:
            return self._last_row
        end = bisect_right(self._cumulative, rank)
        if end:
            rank -= self._cumulative[end - 1]
        score, choices, weight = self._ends[end]
        rank, pivot_rank = divmod(rank, weight)
        word = [-v for v in self._gauge]
        word[0] = 1
        for columns, (s, weight) in zip(self._pivots, choices):
            pivot_rank, subset = divmod(pivot_rank, weight)
            _write_subset(word, self._gauge, columns, s, weight, subset, rng)
        for layer in reversed(range(len(self._free))):
            pattern, columns, weights = self._free[layer]
            for s, weight in enumerate(weights):
                previous = tuple(x - s * a for x, a in zip(score, pattern))
                mass = self._layers[layer].get(previous, 0) * weight
                if rank < mass:
                    rank, subset = divmod(rank, weight)
                    _write_subset(word, self._gauge, columns, s, weight, subset, rng)
                    score = previous
                    break
                rank -= mass
        return tuple(word)

    def sample(self, rng=None):
        """Draw one eligible row, or raise UnextendibleRows if the count is zero.

        An optional random.Random instance provides randrange and sample.
        A uniform integer picks a profile with its full binomial weight.
        Uniform subsets realize that profile without per-cell big-integer
        unranking. The default uses the system random source.
        """
        if not self.count:
            raise UnextendibleRows("no eligible oriented sign row")
        if rng is None:
            rng = SystemRandom()
        return self._decode(rng.randrange(self.count), rng)
