"""Indexed signs for exact-length packet certificates, in the dense replay's ordering.

All colours are binary linear forms whose masks contain bit zero. Each pair
(2j, 2j+1) therefore contains both colours and has rank j within either class.
Neither packet widths nor polynomial lengths are used as allocation sizes.
"""

from dataclasses import dataclass
from operator import index as integer_index


def _parity(value):
    return value.bit_count() & 1


@dataclass(frozen=True)
class _Node:
    kind: str
    length: int
    bits: int
    mask: int
    left: "_Node | None" = None
    right: "_Node | None" = None


def _seed(exponent, bits):
    return _Node("seed", 1 << exponent, bits, 1)


def _aligned(node, mask):
    if node.mask == mask:
        return node
    return _Node("align", node.length, node.bits, mask, node)


def _product(left, right):
    return _Node("product", 2*left.length*right.length, left.bits, left.mask,
                 left, _aligned(right, left.mask))


def _wrap(edges, centre):
    # The two exterior intervals are concatenated in the stored edge node.
    mask = (edges.mask << centre.bits) | centre.mask
    return _Node("wrap", edges.length+centre.length, 1+edges.bits+centre.bits,
                 mask, edges, centre)


def _compile(plan):
    # First determine the least width of every arithmetic subtree, then build
    # each required padded version from the leaves up. The traversal is iterative.
    order = []
    pending = list(plan.pieces)
    while pending:
        p = pending.pop()
        order.append(p)
        pending.extend(step.middle for step in p.multipliers)
    widths = {}
    for p in reversed(order):
        widths[id(p)] = max((2+widths[id(s.middle)] for s in p.multipliers), default=1)

    visits = []
    pending = [(p, widths[id(p)]) for p in plan.pieces]
    while pending:
        p, bits = pending.pop()
        visits.append((p, bits))
        pending.extend((step.middle, bits-2) for step in p.multipliers)
    nodes = {}
    for p, bits in reversed(visits):
        node = _seed(p.seed_exponent, bits)
        for step in p.multipliers:
            edges = _Node("golay_edges", 2 << step.exterior_exponent, 1, 1)
            middle = nodes[id(step.middle), bits-2]
            node = _product(node, _wrap(edges, middle))
        nodes[id(p), bits] = node

    if plan.centre not in (1, 2):
        raise ValueError("expected a one- or two-tap centre")
    result = _seed(plan.centre-1, 1)
    for p in plan.pieces:
        outer = nodes[id(p), widths[id(p)]]
        constant = _aligned(_seed(0, outer.bits), outer.mask)
        result = _wrap(_product(constant, outer), result)
    if result.length != plan.length:
        raise ValueError("certificate length disagrees with its constituent packets")
    return result


def _golay_sign(length, time, second):
    # In the repository's Turyn doubling convention (a,b) -> ((a,b),(-a,b)).
    # The first word changes sign at each adjacent high-to-low bit transition 10.
    negative = _parity((time >> 1) & ~time)
    if second and 2*time+1 < length:
        negative ^= 1
    return 1-2*negative


def _step(node, time, index, colour, transpose):
    """Yield a child query and receive its unique signed neighbour back."""
    if node.kind in ("seed", "golay_edges"):
        row, col = index & 1, colour
        if transpose:
            row, col = col, row
        if node.kind == "seed":
            reverse = node.length-1-time
            if row == 0:
                sign = _golay_sign(node.length, time, col)
            elif col == 0:
                sign = -_golay_sign(node.length, reverse, True)
            else:
                sign = _golay_sign(node.length, reverse, False)
        else:
            g = node.length//2
            side, j = divmod(time, g)
            # Exterior matrices have rows (p,p),(rev q,rev q) on the
            # left and (q,-q),(-rev p,rev p) on the right.
            sign = _golay_sign(g, g-1-j if row else j, side ^ row)
            if side and row != col:
                sign = -sign
        return (index & ~1) | colour, sign

    left, right = node.left, node.right
    if node.kind == "align":
        different_bits = node.mask ^ left.mask
        old_index = index ^ _parity(index & different_bits)
        other, sign = yield left, time, old_index, colour, transpose
        return other ^ _parity(other & different_bits), sign

    if node.kind == "product":
        left_time, remainder = divmod(time, 2*right.length)
        through, right_time = divmod(remainder, right.length)
        if transpose:
            left, right = right, left
            left_time, right_time = right_time, left_time
        middle, first = yield left, left_time, index, through, transpose
        other, second = yield right, right_time, middle, colour, transpose
        return other, first*second

    half = 1 << (left.bits+right.bits)
    outer_bit, inner_index = divmod(index, half)
    right_width = 1 << right.bits
    x, y = divmod(inner_index, right_width)
    a = left.length//2
    if a <= time < a+right.length:
        reflected = outer_bit ^ transpose
        middle_time = time-a
        if reflected:
            middle_time = right.length-1-middle_time
        wanted = colour ^ _parity(x & left.mask)
        other, sign = yield right, middle_time, y, wanted, bool(outer_bit)
        return (1-outer_bit)*half + x*right_width + other, -sign if reflected else sign
    edge_time = time if time < a else time-right.length
    if outer_bit:
        edge_time = left.length-1-edge_time
    wanted = colour ^ _parity(y & right.mask)
    other, sign = yield left, edge_time, x, wanted, bool(outer_bit ^ transpose)
    return outer_bit*half + other*right_width+y, sign


class IndexedHadamard:
    """Evaluate the same signs as the dense cyclic shift of spread_packet(plan.packet()).

    A tap query visits both children of a product and one child of a wrap.
    Its number of arithmetic operations is linear in the expanded certificate
    tree size. Label and time arithmetic uses arbitrary-precision integers.
    Optional doublings prepend a Sylvester Walsh factor to the base matrix.
    """

    def __init__(self, plan, extra_doublings=0):
        extra_doublings = integer_index(extra_doublings)
        if extra_doublings < 0:
            raise ValueError("extra doublings must be nonnegative")
        self._root = _compile(plan)
        self.length = self._root.length
        self.width = 1 << self._root.bits
        self._base_order = self.width*self.length
        self.order = self._base_order << extra_doublings

    def neighbour(self, time, index, colour, *, transpose=False):
        """Return the sparse coefficient's (label, sign) on the requested colour."""
        time, index, colour = map(integer_index, (time, index, colour))
        if not 0 <= time < self.length or not 0 <= index < self.width or colour not in (0, 1):
            raise ValueError("packet time, index or colour out of range")
        # An explicit evaluation stack also handles long chains of wrapped pieces.
        stack = [_step(self._root, time, index, colour, transpose)]
        answer = None
        while stack:
            try:
                child_query = stack[-1].send(answer)
            except StopIteration as done:
                stack.pop()
                answer = done.value
            else:
                stack.append(_step(*child_query))
                answer = None
        return answer

    def entry(self, row, column):
        """Read a zero-based ordinary Hadamard entry without expanding a coefficient."""
        row, column = integer_index(row), integer_index(column)
        if not 0 <= row < self.order or not 0 <= column < self.order:
            raise ValueError("Hadamard row or column out of range")
        # Walsh is the outer Kronecker factor. Its labels index whole base matrices.
        walsh_row, base_row = divmod(row, self._base_order)
        walsh_col, base_col = divmod(column, self._base_order)
        walsh_sign = 1-2*_parity(walsh_row & walsh_col)
        row_time, row_label = divmod(base_row, self.width)
        col_time, col_label = divmod(base_col, self.width)
        colour = _parity(col_label & self._root.mask)
        other, sign = self.neighbour((row_time-col_time) % self.length, row_label, colour)
        return walsh_sign*sign*(1-2*_parity((other & col_label) >> 1))
