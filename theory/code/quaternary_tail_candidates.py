"""Exact tails for a prescribed quaternary head and an orthogonal prefix."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from operator import index

import numpy as np
from sympy import Matrix, ZZ_I
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices import DomainMatrix
from sympy.utilities.iterables import strongly_connected_components

from .modular_goethals_seidel import _pack_signs
from .odd_pivot_completion import _sign_matrix
from .quaternary_fiber_selection import _word


_UNITS = tuple(ZZ_I(x, y) for x, y in ((1, 0), (0, 1), (-1, 0), (0, -1)))


@dataclass(frozen=True)
class ConferenceTailCoherence:
    native_rows: int
    tail_width: int
    column_pair: tuple[int, int]
    column_product: int
    maximum_odd_support: int

    @property
    def coherence(self):
        return abs(self.column_product)

    @property
    def forces_singleton(self):
        return (self.maximum_odd_support < 3 or
                self.coherence * self.maximum_odd_support < self.native_rows)


def _conference_tail_signs(real_tail):
    if isinstance(real_tail, np.ndarray) and real_tail.dtype != object:
        signs = real_tail
        if (signs.ndim != 2 or not np.issubdtype(signs.dtype, np.integer)
                or np.any((signs != 1) & (signs != -1))):
            raise ValueError("expected a rectangular array of integer signs")
    else:
        signs = np.asarray(_sign_matrix(real_tail), dtype=np.int8)
    a, b = signs.shape
    if a % 4 != 2 or b % 4 or b < a:
        raise ValueError("expected a rows with a = 2 modulo 4 and width b >= a divisible by 4")
    rows = _pack_signs(signs)
    if any(2 * (x ^ y).bit_count() != b for x, y in combinations(rows, 2)):
        raise ValueError("the real tail rows must be mutually orthogonal")
    return signs


def conference_tail_coherence(real_tail):
    """Certify an upper bound on imaginary support in a single-pivot frame.

    Give B as literal integer signs, with a orthogonal rows of width b.
    The result concerns every extra row of [C+iI | B] after its head is
    phased real, for any symmetric conference C of order a. The indicated
    zero-based column pair attains the largest absolute inner product.
    A false forces_singleton leaves the existence of extra rows undecided.
    """
    signs = _conference_tail_signs(real_tail)
    a, b = signs.shape

    # Packing costs one bit per sign and avoids forming the b-by-b Gram.
    columns = _pack_signs(signs.T)
    column_pair = (0, 1)
    max_product = a - 2 * (columns[0] ^ columns[1]).bit_count()
    for j, k in combinations(range(b), 2):
        inner = a - 2 * (columns[j] ^ columns[k]).bit_count()
        if abs(inner) > abs(max_product):
            column_pair, max_product = (j, k), inner
    bound = (b * b - a * (a - 1)) // b
    maximum_odd_support = bound if bound % 2 else bound - 1
    return ConferenceTailCoherence(a, b, column_pair, max_product, maximum_odd_support)


def singleton_pivot_margins(conference, real_tail):
    """Return one exact necessary margin for each possible imaginary pivot.

    Use a literal symmetric conference C and the integer sign tail B of
    [C+iI | B]. A negative margin excludes that column as the sole imaginary
    position of a new row with real head. A nonnegative margin permits the
    inequality only. All negative margins together with a coherence
    certificate forcing singleton support exclude every additional row.
    """
    signs = _conference_tail_signs(real_tail)
    a, b = signs.shape
    c = np.asarray(conference)
    if (c.shape != (a, a) or c.dtype.kind not in "iu"
            or not np.array_equal(c, c.T) or np.any(c.diagonal())
            or not np.array_equal((c == 1) | (c == -1), ~np.eye(a, dtype=bool))):
        raise ValueError("expected a symmetric integer conference matrix of the native order")
    # Each absolute row sum below is at most b*a*(a-1). Use Python
    # integers if a fixed-width accumulator cannot hold this upper bound.
    dtype = np.int64 if b * a * (a - 1) <= np.iinfo(np.int64).max else object
    c = c.astype(dtype)
    signs = signs.astype(dtype, copy=False)
    if not np.array_equal(c @ c, (a - 1) * np.eye(a, dtype=dtype)):
        raise ValueError("the conference matrix must have Gram (a-1)I")
    projected = c @ signs
    margins = []
    for start in range(0, b, 64):
        stop = min(start + 64, b)
        block = np.abs(signs[:, start:stop].T @ projected)
        block[np.arange(stop - start), np.arange(start, stop)] = 0
        margins.extend(int(x) - a * (a - 1) for x in block.sum(axis=1))
    return tuple(margins)


def _inner(left, right):
    counts = [0] * 4
    for a, b in zip(left, right):
        counts[(a - b) % 4] += 1
    return ZZ_I(counts[0] - counts[2], counts[1] - counts[3])


def _prefix_rows(prefix, width, minimum_width=0):
    shape = getattr(prefix, "shape", None)
    if shape is not None:
        if len(shape) != 2:
            raise ValueError("expected a matrix of prefix rows")
        prefix = prefix.tolist()
    try:
        rows = tuple(_word(row) for row in prefix)
        if width is not None:
            width = index(width)
    except TypeError as exc:
        raise ValueError("expected an iterable of rows and an integer width") from exc
    if width is None:
        if shape is not None:
            width = shape[1]
        elif rows:
            width = len(rows[0])
        else:
            raise ValueError("an empty prefix needs an explicit width")
    if ((shape is not None and shape[1] != width) or width < minimum_width
            or any(len(row) != width for row in rows)):
        raise ValueError("prefix and head must fit the specified width")
    if any(_inner(a, b) for a, b in combinations(rows, 2)):
        raise ValueError("prefix rows must be mutually orthogonal")
    return rows, width


def quaternary_tail_candidates(prefix, head, *, width=None):
    """Yield all fourth-root exponent rows with this head orthogonal to the prefix.

    The prefix is a rectangular array or iterable of rows, and exponents are
    integers in 0..3. For an empty list of rows specify the full ``width``.
    An array with shape (0, N) already specifies it. The head may be empty
    or may occupy the entire word. Invalid inputs raise ValueError.

    If the tail width is b and its coefficient matrix has complex rank r,
    a consistent system requires exactly 4**(b-r) free-coordinate trials
    when the generator is exhausted. Globally phased rows remain distinct.
    """
    head = _word(head)
    rows, width = _prefix_rows(prefix, width, len(head))

    # Conjugate the known prefix rows so the new tail enters linearly.
    tail_width = width - len(head)
    equations = []
    for row in rows:
        coefficients = [_UNITS[-e % 4] for e in row[len(head):]]
        equations.append(coefficients + [-_inner(head, row)])
    augmented = DomainMatrix(equations, (len(rows), tail_width + 1), ZZ_I)
    reduced, denominator, pivots = augmented.rref_den()
    if tail_width in pivots:  # The augmented column is a pivot: 0 = nonzero.
        return
    pivot_set = set(pivots)
    free = [j for j in range(tail_width) if j not in pivot_set]
    exponents = {denominator * unit: e for e, unit in enumerate(_UNITS)}
    reduced_rows = reduced.to_list()
    forms = [(row[-1], [row[j] for j in free]) for row in reduced_rows[:len(pivots)]]

    for assignment in product(range(4), repeat=len(free)):
        tail = [0] * tail_width
        for j, e in zip(free, assignment):
            tail[j] = e
        for j, (rhs, weights) in zip(pivots, forms):
            value = rhs
            for weight, e in zip(weights, assignment):
                value -= weight * _UNITS[e]
            if value not in exponents:
                break
            tail[j] = exponents[value]
        else:
            yield head + tuple(tail)


def odd_gaussian_tail_membership(prefix, heads, *, width=None):
    """Test all heads for an orthogonal Gaussian-integer tail odd modulo 1+i.

    Return one boolean per head in input order. Use the same prefix and
    fourth-root exponents as quaternary_tail_candidates. All heads in the
    batch must have the same length. An empty list of prefix rows needs an
    explicit width. An odd Gaussian integer has real and imaginary parts
    of opposite parity. False rules out a fourth-root tail, while True
    certifies a tail with odd Gaussian entries, possibly of larger norm.
    """
    rows, width = _prefix_rows(prefix, width)
    shape = getattr(heads, "shape", None)
    if shape is not None:
        if len(shape) != 2 or shape[1] > width:
            raise ValueError("expected a matrix of heads fitting the width")
        heads = heads.tolist()
    try:
        heads = tuple(_word(head) for head in heads)
    except TypeError as exc:
        raise ValueError("expected an iterable of heads") from exc
    if not heads:
        return ()
    split = len(heads[0])
    if split > width or any(len(head) != split for head in heads):
        raise ValueError("all heads must have the same length and fit the width")
    if not rows:
        return (True,) * len(heads)
    if split == width:
        return tuple(not any(_inner(head, row) for row in rows) for head in heads)

    # Write the tail as 1 + (1+i)z. Realify the map from z to its scores,
    # stacking real coordinates above imaginary ones on both sides.
    coefficients = [[_UNITS[-e % 4] for e in row[split:]] for row in rows]
    baseline = [sum(line, ZZ_I.zero) for line in coefficients]
    real = Matrix([[int(c.x - c.y) for c in line] for line in coefficients])
    imag = Matrix([[int(c.x + c.y) for c in line] for line in coefficients])
    basis = hermite_normal_form(real.row_join(-imag).col_join(imag.row_join(real)))

    scores = [[-_inner(head, row) - offset for head in heads]
              for row, offset in zip(rows, baseline)]
    targets = Matrix([[int(c.x) for c in line] for line in scores]
                     + [[int(c.y) for c in line] for line in scores])
    if basis.rows == basis.cols:
        coordinates = basis.upper_triangular_solve(targets)
        return tuple(all(c.is_Integer for c in coordinates[:, j])
                     for j in range(len(heads)))

    # An HNF basis always has independent columns. Pivot rows determine
    # the coordinates; the remaining rows test membership in their span.
    pivot_rows = basis.T.rref()[1]
    square = basis.extract(pivot_rows, range(basis.cols))
    coordinates = square.inv() * targets.extract(pivot_rows, range(targets.cols))
    residual = basis * coordinates - targets
    return tuple(all(c.is_Integer for c in coordinates[:, j]) and not any(residual[:, j])
                 for j in range(len(heads)))


def uniform_conflict_probabilities(pools):
    """Return exact pairwise nonorthogonality probabilities for uniform pool draws.

    Rows have a common width. Each nonempty pool is sampled uniformly over
    its entries, independently of other pools. The diagonal is set to zero.
    """
    pools = tuple(tuple(_word(row) for row in pool) for pool in pools)
    if any(not pool for pool in pools):
        raise ValueError("a uniform draw requires a nonempty pool")
    if len({len(row) for pool in pools for row in pool}) > 1:
        raise ValueError("all pool rows must have a common width")
    result = [[Fraction(0) for _ in pools] for _ in pools]
    for i, j in combinations(range(len(pools)), 2):
        conflicts = sum(bool(_inner(a, b)) for a in pools[i] for b in pools[j])
        result[i][j] = result[j][i] = Fraction(conflicts, len(pools[i]) * len(pools[j]))
    return tuple(tuple(row) for row in result)


def select_binary_section(pools):
    """Return an orthogonal selection from lists of at most two rows, or None.

    Each forbidden pair of choices gives a 2-SAT clause. A singleton can
    serve as both choices, so no special clause is needed for forced rows.
    """
    choices = [tuple(_word(row) for row in pool) for pool in pools]
    if any(len(pool) > 2 for pool in choices):
        raise ValueError("binary selection needs at most two choices per position")
    if len({len(row) for pool in choices for row in pool}) > 1:
        raise ValueError("all pool rows must have a common width")
    if any(not pool for pool in choices):
        return None
    choices = [pool * 2 if len(pool) == 1 else pool for pool in choices]
    vertices = list(range(2 * len(choices)))
    edges = []
    for i, j in combinations(range(len(choices)), 2):
        for a, left in enumerate(choices[i]):
            for b, right in enumerate(choices[j]):
                if _inner(left, right):
                    # Choosing one endpoint forces the other row's opposite choice.
                    edges.append((2 * i + a, 2 * j + (1 - b)))
                    edges.append((2 * j + b, 2 * i + (1 - a)))

    # SymPy returns components in reverse topological order (sinks first).
    order = {}
    for rank, component in enumerate(strongly_connected_components((vertices, edges))):
        order.update((literal, rank) for literal in component)
    section = []
    for i, pool in enumerate(choices):
        first, second = order[2 * i], order[2 * i + 1]
        if first == second:
            return None
        section.append(pool[0] if first < second else pool[1])
    return tuple(section)
