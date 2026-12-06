"""Select maximum orthogonal mixtures of two internally perpendicular row banks."""

from collections import deque
from dataclasses import dataclass
from functools import reduce
from operator import xor

from sympy import Matrix
from sympy.utilities.iterables import strongly_connected_components

from .quaternary_fiber_selection import _word
from .quaternary_prefix_completion import complete_quaternary_prefix
from .quaternary_simplex_completion import complete_quaternary_last_three
from .quaternary_tail_candidates import _inner, _prefix_rows


def _bipartite_mates(neighbors, right_count):
    """Return both mate lists in a maximum matching, using -1 for unmatched vertices."""
    left_count = len(neighbors)
    left_mate = [-1] * left_count
    right_mate = [-1] * right_count
    for root in range(left_count):
        # Augment a maximum matching on the preceding left vertices.
        todo = deque([root])
        previous = {}
        endpoint = -1
        while todo and endpoint < 0:
            a = todo.popleft()
            for b in neighbors[a]:
                if b in previous:
                    continue
                previous[b] = a
                if right_mate[b] < 0:
                    endpoint = b
                    break
                todo.append(right_mate[b])
        while endpoint >= 0:
            a = previous[endpoint]
            old = left_mate[a]
            left_mate[a], right_mate[endpoint] = endpoint, a
            endpoint = old
    return left_mate, right_mate


def _maximum_mixture_chain(neighbors, right_count):
    """Initial independent set and successive free components of maximum cuts.

    The left vertices are 0..len(neighbors)-1. The right vertices follow.
    Each list of neighbors uses local right indices, beginning at zero.
    """
    left_count = len(neighbors)
    left_mate, right_mate = _bipartite_mates(neighbors, right_count)

    source, sink = left_count + right_count, left_count + right_count + 1
    edges = []
    for a, adjacent in enumerate(neighbors):
        edges.append((source, a) if left_mate[a] < 0 else (a, source))
        # Infinite-capacity forward arcs remain after one unit of flow.
        edges.extend((a, left_count + b) for b in adjacent)
        if left_mate[a] >= 0:
            edges.append((left_count + left_mate[a], a))
    for b, mate in enumerate(right_mate):
        right = left_count + b
        edges.append((right, sink) if mate < 0 else (sink, right))

    outgoing = [[] for _ in range(sink + 1)]
    incoming = [[] for _ in range(sink + 1)]
    for a, b in edges:
        outgoing[a].append(b)
        incoming[b].append(a)

    def reachable(start, adjacency):
        seen = {start}
        todo = [start]
        while todo:
            for vertex in adjacency[todo.pop()]:
                if vertex not in seen:
                    seen.add(vertex)
                    todo.append(vertex)
        return seen

    source_side = reachable(source, outgoing)
    sink_side = reachable(sink, incoming)
    fixed = source_side | sink_side
    # SymPy returns the components in reverse topological order.
    components = strongly_connected_components((list(range(sink + 1)), edges))
    free = tuple(frozenset(c) for c in components if c[0] not in fixed)
    initial = frozenset(v for v in range(source) if (v < left_count) == (v in source_side))
    return initial, free


@dataclass(frozen=True)
class TwoBankSelection:
    maximum_height: int
    maximum_prefix: tuple
    exchange_sizes: tuple[int, ...]
    certificate: str
    square: Matrix | None
    exchange_pair: tuple = ()


def select_quaternary_two_banks(prefix, left_bank, right_bank):
    """Find a maximum mixture and test whether it certifies completion.

    The fixed prefix at width N=2 modulo 4 must have first row and column
    all exponent zero. Bank rows use integer phase exponents 0..3, may be
    freely phased and must be perpendicular within each bank and to the
    prefix. A shared projective line is included just once.

    A 'one_row_exchange' square preserves the intersection of two maximum
    mixtures. The first row in exchange_pair belongs to maximum_prefix.
    A 'no_certificate' result gives the exact maximum height of the supplied
    banks and leaves completion of the fixed prefix undecided.
    """
    prefix, width = _prefix_rows(prefix, None)
    if width % 4 != 2 or not prefix or any(prefix[0]) or any(p[0] for p in prefix):
        raise ValueError("expected width N = 2 modulo 4 and a dephased nonempty prefix")

    def bank_rows(bank):
        rows = []
        for raw in bank:
            row = _word(raw)
            if len(row) != width:
                raise ValueError("a bank row must have the prefix width")
            line = tuple((e - row[0]) % 4 for e in row)
            if any(_inner(line, other) for other in prefix):
                raise ValueError("bank rows must be perpendicular to the prefix")
            if any(_inner(line, other) for other in rows):
                raise ValueError("each bank must be internally perpendicular")
            rows.append(line)
        return tuple(rows)

    left, right = bank_rows(left_bank), bank_rows(right_bank)
    shared = set(left) & set(right)
    base = prefix + tuple(row for row in left if row in shared)
    left = tuple(row for row in left if row not in shared)
    right = tuple(row for row in right if row not in shared)
    labels = left + right
    neighbors = [tuple(j for j, b in enumerate(right) if _inner(a, b)) for a in left]
    initial, free = _maximum_mixture_chain(neighbors, len(right))
    height = len(base) + len(initial)
    sizes = tuple(len(component) // 2 for component in free)

    def mixture(indices):
        return base + tuple(labels[i] for i in sorted(indices))

    def mask(row):
        return sum((e % 2) << j for j, e in enumerate(row))

    def complete(rows):
        square = complete_quaternary_prefix(rows)
        if square is None:
            raise ArithmeticError("a certified terminal prefix failed to complete")
        return square

    first = mixture(initial)
    if height >= width - 3:
        square = complete_quaternary_last_three(first)
        return TwoBankSelection(height, first, sizes, "at_most_three_missing", Matrix(square))
    if height < width - 4:
        return TwoBankSelection(height, first, sizes, "no_certificate", None)

    chosen = initial
    parity = reduce(xor, map(mask, first), 0)
    if parity:
        return TwoBankSelection(height, first, sizes, "nonzero_mask_sum", complete(first))

    # Every maximum cut is the forced source side plus free components.
    # If this chain has zero mask sum throughout, every toggle has sum zero.
    exchange = None
    for component in free:
        if exchange is None and len(component) == 2:
            removed, = chosen & component
            added, = component - chosen
            exchange = chosen, removed, added
        chosen = chosen ^ component
        parity ^= reduce(xor, (mask(labels[i]) for i in component), 0)
        if parity:
            rows = mixture(chosen)
            return TwoBankSelection(height, rows, sizes, "nonzero_mask_sum", complete(rows))
    if exchange is not None:
        previous, removed, added = exchange
        common = mixture(previous - {removed})
        return TwoBankSelection(height, mixture(previous), sizes, "one_row_exchange",
                                complete(common), (labels[removed], labels[added]))
    return TwoBankSelection(height, first, sizes, "no_certificate", None)
