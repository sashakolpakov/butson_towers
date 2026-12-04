"""Exact sign rows with a prescribed off-diagonal column Gram."""

from math import isqrt
from operator import index

import numpy as np


def _integer(value):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("expected an integer")
    try:
        return index(value)
    except TypeError as exc:
        raise ValueError("expected an integer") from exc


def _levels(width, bound):
    width, bound = _integer(width), _integer(bound)
    if width < 1 or bound < 0:
        raise ValueError("width must be positive and bound nonnegative")
    # A block has 2b input bits, one graph bit, and any extra character bits.
    return tuple((b, 1 << max(2*b + 1, (4*width - 1).bit_length()))
                 for b in range(1, (bound // 4).bit_length() + 1))


def absorber_row_count(width, bound):
    """Row reserve shared by every deficit of this width and magnitude bound."""
    width = _integer(width)
    levels = _levels(width, bound)
    return (width - 1) * sum(size for _, size in levels)


def _quadratic(word, even_positions):
    return (word & (word >> 1) & even_positions).bit_count() % 2


def _walsh_row(point, width):
    return tuple(1 - 2*((point & mask).bit_count() % 2) for mask in range(width))


def _deficit_matrix(deficit):
    matrix = np.asarray(deficit, dtype=object)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not matrix.shape[0]:
        raise ValueError("the deficit must be a nonempty square matrix")
    rows = tuple(tuple(_integer(x) for x in row) for row in matrix)
    for i, row in enumerate(rows):
        if row[i] != 0 or any(x != rows[j][i] for j, x in enumerate(row)):
            raise ValueError("the deficit must be symmetric with zero diagonal")
        if any(x % 4 for x in row):
            raise ValueError("the deficit must consist of multiples of four")
    return rows


def _materialize(recipe):
    matrix = np.empty((recipe.row_count, recipe.width), dtype=np.int64)
    for i, row in enumerate(recipe):
        matrix[i] = row
    return matrix


class SignAbsorber:
    """A replayable rectangular sign matrix, represented by its deficit alone.

    The input is symmetric, with zero diagonal and off-diagonal entries in
    4Z. Iterating yields rows. ``materialize()`` returns an int64 array whose
    column Gram equals ``row_count * I + deficit``.
    """

    def __init__(self, deficit, bound):
        self.deficit = _deficit_matrix(deficit)
        self.width = len(self.deficit)
        self.bound = _integer(bound)
        self._levels = _levels(self.width, self.bound)
        self.row_count = absorber_row_count(self.width, self.bound)
        if any(abs(x) > self.bound for row in self.deficit for x in row):
            raise ValueError("the deficit must consist of bounded multiples of four")

    def _star(self, pivot, b, size):
        # A character is labeled by (lambda, beta, gamma), with lambda low.
        graph_bit = 1 << (2*b)
        even_positions = (graph_bit - 1) // 3
        weight = 1 << (b + 1)
        characters = []
        for j, target in enumerate(self.deficit[pivot]):
            if j > pivot and abs(target) & weight:
                gamma, lam = divmod(j, graph_bit)
                mask = (2*gamma + 1)*graph_bit + lam
                # The pivot's Walsh coefficient is -weight * (-1)^Q(lambda).
                phase = 1 - 2*_quadratic(lam, even_positions)
                sign = -phase if target > 0 else phase
            else:
                gamma, label = divmod(j, graph_bit - 1)
                mask = 2*gamma*graph_bit + label + 1
                sign = 1
            characters.append((mask, sign))

        for point in range(size):
            row = [sign * (1 - 2*((point & mask).bit_count() % 2))
                   for mask, sign in characters]
            x = point & (graph_bit - 1)
            on_graph = (point < 2*graph_bit and
                        int(bool(point & graph_bit)) == _quadratic(x, even_positions))
            row[pivot] = -1 if on_graph else 1
            yield tuple(row)

    def __iter__(self):
        for pivot in range(self.width - 1):
            for b, size in self._levels:
                yield from self._star(pivot, b, size)

    def materialize(self):
        return _materialize(self)


def _flat_side(width, constant, side):
    width, constant = _integer(width), _integer(constant)
    if width < 1 or constant < 1:
        raise ValueError("width and constant must be positive")
    if side is None:
        # Least power of two at least 16(C+1) sqrt(t), without rounding floats.
        threshold = isqrt((16*(constant + 1))**2 * width - 1) + 1
        return 1 << (threshold - 1).bit_length()
    side = _integer(side)
    if side < 4 or side & (side - 1) or side**2 < width:
        raise ValueError("side must be a power of two at least four with side² >= width")
    return side


def flat_absorber_row_count(width, *, constant=1, side=None):
    """Reserve independent of the target order and of the particular deficit."""
    width = _integer(width)
    side = _flat_side(width, constant, side)
    return 3 * (width - 1) * side**2


def _fiber_characters(quotients, side):
    """Construct pi and signed character labels for the multiples of side."""
    groups = {}
    for j, value in enumerate(quotients):
        if value:
            groups.setdefault(abs(value), []).append(j)
    # Only O(side) values of pi are stored. The final label absorbs leftovers.
    pi = [side - 1] * side
    labels = [None] * len(quotients)
    cursor = fiber = 0
    for magnitude in sorted(groups, reverse=True):
        span = 1 << (magnitude - 1).bit_length()
        if span > side:
            raise ValueError("high fiber magnitude exceeds capacity")
        per_fiber = side // span
        indices = groups[magnitude]
        for first in range(0, len(indices), per_fiber):
            if cursor + span > side or fiber == side - 1:
                raise ValueError("insufficient high fiber capacity")
            # Descending dyadic spans keep every interval aligned. All q
            # divisible by span have constant character on this interval.
            pi[cursor:cursor + magnitude] = [fiber] * magnitude
            for slot, j in enumerate(indices[first:first + per_fiber]):
                q = slot * span
                sign = 1 - 2*((cursor & q).bit_count() % 2)
                labels[j] = (fiber + side*q, sign if quotients[j] > 0 else -sign)
            cursor += span
            fiber += 1
    for slot, j in enumerate(j for j, value in enumerate(quotients) if not value):
        offset, q = divmod(slot, side)
        if fiber + offset >= side - 1:
            raise ValueError("insufficient empty fibers for zero coefficients")
        labels[j] = (fiber + offset + side*q, 1)
    return pi, labels


def _spectrum_frequency(level, copy, side):
    """Invert the triangular Walsh sign equations, with copy as the free bits."""
    mask = side**2 // 2
    quadratic = 0
    for h in range(side.bit_length() - 1):
        even = ((level >> h) & 1) ^ quadratic
        odd = (copy >> h) & 1
        mask |= (even + 2*odd) << (2*h)
        quadratic ^= even & odd
    return mask


def _spectrum_pairs(remainders, side):
    # The Walsh coefficients are -2(side-1)+4k, with side/2 independent
    # labels for every k. Allocate labels separately in the two blocks.
    left_count, right_count = [0] * side, [0] * side
    left, right = [], []
    for remainder in remainders:
        delta = remainder // 4
        for b in range(max(0, -delta), min(side, side - delta)):
            a = b + delta
            if left_count[a] < side // 2 and right_count[b] < side // 2:
                break
        else:
            raise ValueError("insufficient low spectrum capacity")
        left.append((_spectrum_frequency(a, left_count[a], side), 1))
        right.append((_spectrum_frequency(b, right_count[b], side), 1))
        left_count[a] += 1
        right_count[b] += 1
    return left, right


def _spectrum_sign(point, side):
    top = side**2 // 2
    x = point & (top - 1)
    high = x.bit_length() - 1
    if high < 0 or high % 2:
        return 1
    z = x ^ (1 << high)
    return -1 if bool(point & top) == _quadratic(z, (side**2 - 1) // 3) else 1


class FlatSignAbsorber:
    """A quadratic-size reserve for deficits with bounded row energy.

    For width t and integer C>=1 the default side guarantees capacity if
    each row has norm at most C*t and each entry has magnitude at most
    C*t**(3/4). A smaller explicit dyadic side is allowed when its actual
    fiber and spectrum capacities suffice. Iteration keeps only one star's
    labels alongside the given deficit. ``column(j)`` evaluates one column.
    """

    def __init__(self, deficit, *, constant=1, side=None):
        self.deficit = _deficit_matrix(deficit)
        self.width = len(self.deficit)
        self.side = _flat_side(self.width, constant, side)
        self.row_count = 3 * (self.width - 1) * self.side**2

    def _generate(self, columns):
        p = self.side
        for i in range(self.width - 1):
            leaves = [j for j in range(self.width) if j != i]
            values = [self.deficit[i][j] if j > i else 0 for j in leaves]
            quotients = [v // p if v >= 0 else -((-v) // p) for v in values]
            pi, high = _fiber_characters(quotients, p)
            left, right = _spectrum_pairs([v - p*a for v, a in zip(values, quotients)], p)
            for block, labels in enumerate((high, left, right)):
                labels.insert(i, (0, 1))
                selected = [(j, *labels[j]) for j in columns]
                for point in range(p*p):
                    if block == 0:
                        x, y = point % p, point // p
                        pivot = 1 - 2*((x & pi[y]).bit_count() % 2)
                    else:
                        pivot = _spectrum_sign(point, p)
                        if block == 2:
                            pivot = -pivot
                    yield tuple(pivot if j == i else sign * (1 - 2*((point & mask).bit_count() % 2))
                                for j, mask, sign in selected)

    def __iter__(self):
        return self._generate(range(self.width))

    def column(self, j):
        j = _integer(j)
        if not 0 <= j < self.width:
            raise ValueError("column index is outside the frame")
        return (row[0] for row in self._generate((j,)))

    def materialize(self):
        return _materialize(self)


class CompletedSignPrefix:
    """A sign prefix, its parity correction, full Walsh periods and an absorber."""

    def __init__(self, start, period, absorber, row_count):
        self.start = start
        self.period = period
        self.absorber = absorber
        self.row_count = row_count
        self.width = absorber.width
        self.padding = row_count - len(start) - absorber.row_count

    def column(self, j):
        j = _integer(j)
        if not 0 <= j < self.width:
            raise ValueError("column index is outside the frame")
        yield from self.start[:, j]
        for i in range(self.padding):
            yield 1 - 2*(((i % self.period) & j).bit_count() % 2)
        if isinstance(self.absorber, FlatSignAbsorber):
            yield from self.absorber.column(j)
        else:
            for row in self.absorber:
                yield row[j]

    def materialize(self):
        result = np.empty((self.row_count, self.width), dtype=np.int64)
        result[:len(self.start)] = self.start
        for i in range(self.padding):
            result[len(self.start) + i] = _walsh_row(i % self.period, self.width)
        for i, row in enumerate(self.absorber, start=len(self.start) + self.padding):
            result[i] = row
        return result


def complete_sign_prefix(prefix, target_rows=None, *, bound=None, width=None,
                         method="digits", constant=1, side=None, materialize=True):
    """Extend the given sign rows to orthogonal columns, preserving the prefix.

    An optional target length must be a positive multiple of four with room
    for one parity row, the sign absorber and Walsh padding. With no target,
    use at most three padding rows. ``bound`` fixes the absorber size across
    inputs. By default use the actual maximum deficit after parity correction.
    With method="flat" the fixed reserve is flat_absorber_row_count(width,
    constant=constant, side=side). An empty prefix can be supplied as a (0, t)
    array or as [] with width=t. Set materialize=False to stream individual
    columns of the finished frame, without allocating the full output array.
    """
    raw = np.asarray(prefix) if isinstance(prefix, np.ndarray) else np.asarray(prefix, dtype=object)
    if width is not None:
        width = _integer(width)
        if width < 1:
            raise ValueError("width must be positive")
        if raw.shape == (0,):
            raw = raw.reshape(0, width)
    if raw.ndim != 2 or not raw.shape[1] or width not in (None, raw.shape[1]):
        raise ValueError("the prefix must have the declared positive width")
    height, width = raw.shape
    if raw.size and not np.issubdtype(raw.dtype, np.integer):
        if raw.dtype != object:
            raise ValueError("the prefix must consist of integer signs")
        entries = [_integer(x) for x in raw.flat]
        if any(abs(x) != 1 for x in entries):
            raise ValueError("the prefix must consist of signs")
        raw = np.asarray(entries, dtype=np.int64).reshape(height, width)
    if np.any((raw != 1) & (raw != -1)):
        raise ValueError("the prefix must consist of signs")
    prefix = raw.astype(np.int64, copy=False)

    period = 1 << max(2, (width - 1).bit_length())
    if target_rows is None:
        remainder = (-height - 1) % 4
    else:
        target_rows = _integer(target_rows)
        if target_rows <= height or target_rows % 4:
            raise ValueError("target must be a multiple of four longer than the prefix")
        remainder = (target_rows - height - 1) % period
    padding = np.asarray([_walsh_row(i, width) for i in range(remainder)],
                         dtype=np.int64).reshape(remainder, width)
    start = np.vstack((prefix, padding))
    # Choosing the parity sign as the column product makes each negative
    # count even. At a multiple of four all column correlations lie in 4Z.
    start = np.vstack((start, np.prod(start, axis=0, dtype=np.int64)))
    deficit = -(start.T @ start)
    np.fill_diagonal(deficit, 0)
    if method == "flat":
        if bound is not None and int(np.max(np.abs(deficit))) > _integer(bound):
            raise ValueError("prefix deficit exceeds its bound")
        absorber = FlatSignAbsorber(deficit, constant=constant, side=side)
    elif method == "digits":
        absorber = SignAbsorber(deficit, int(np.max(np.abs(deficit))) if bound is None else bound)
    else:
        raise ValueError("method must be 'digits' or 'flat'")
    used = len(start) + absorber.row_count
    target_rows = used if target_rows is None else target_rows
    if used > target_rows:
        raise ValueError(f"insufficient reserve: at least {used} rows required for this padding")

    recipe = CompletedSignPrefix(start, period, absorber, target_rows)
    return recipe.materialize() if materialize else recipe
