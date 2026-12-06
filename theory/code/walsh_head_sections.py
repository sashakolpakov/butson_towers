"""Independent quaternary row sections for arbitrary prescribed sign heads."""

from dataclasses import dataclass, field

import numpy as np

from .quaternary_fiber_replacements import _donor, _integer


def _walsh(rows, width):
    parity = np.fromiter((k.bit_count() % 2 for k in range(width)), dtype=np.uint8)
    return 2 * parity[np.arange(rows)[:, None] & np.arange(width)]


@dataclass(frozen=True, eq=False)
class WalshHeadSections:
    """A native exponent frame and independent slots. Physical columns run as (z,w)."""

    native: np.ndarray = field(repr=False)
    _tails: np.ndarray = field(repr=False)
    _h: int
    _u: int
    _simplex_width: int
    _used: int

    @property
    def slot_count(self):
        return len(self._tails)

    @property
    def phase_pair_count(self):
        """Number of independently rotatable column pairs in each slot."""
        return self._h * ((self._u - self._used) // (2 * self.slot_count))

    def row(self, slot, sign_head, pair_phases=None):
        """Return integer fourth-root exponents for the specified complete row.

        The head uses ordinary integer signs +1,-1. Optional pair rotations
        use exponents 0..3, in outer-coordinate order. Omit them for zero
        rotation. The zero-based slot, head and rotations determine this row
        independently of every other choice.
        """
        slot = _integer(slot, "slot")
        if not 0 <= slot < self.slot_count:
            raise ValueError("slot is outside the prepared range")
        a = len(self.native)
        head = np.asarray(sign_head)
        if (head.shape != (a,) or head.dtype.kind not in "iu"
                or not np.all((head == 1) | (head == -1))):
            raise ValueError(f"expected {a} integer signs in the head")
        minus = np.flatnonzero(head == -1)
        result = np.concatenate((np.asarray(2 * (head == -1), dtype=np.uint8),
                                 self._tails[slot]))
        dyadic = result[-self._h * self._u:].reshape(self._h, self._u)
        panel = dyadic[0]
        simplex_end = a * self._simplex_width
        simplex = panel[:simplex_end].reshape(a, self._simplex_width)
        simplex[minus] ^= 2

        r = (a - 2) // 2
        size = 1 + 3 * a + r
        private = panel[simplex_end + slot * size:simplex_end + (slot + 1) * size]
        private[0] = 1
        private[1 + 2 * minus] = 1
        private[2 + 2 * minus] = 3
        private[1 + 2 * a + minus] ^= 2
        private[1 + 3 * a:] ^= 2

        if pair_phases is not None:
            rotations = np.asarray(pair_phases)
            count = self.phase_pair_count
            if (rotations.shape != (count,) or
                    (count and (rotations.dtype.kind not in "iu"
                                or np.any(rotations < 0) or np.any(rotations > 3)))):
                raise ValueError(f"expected {count} integer pair rotations in 0..3")
            levels = count // self._h
            start = self._used + 2 * slot * levels
            pairs = dyadic[:, start:start + 2 * levels].reshape(self._h, levels, 2)
            pairs[:] = (pairs + rotations.astype(np.uint8).reshape(self._h, levels, 1)) % 4
        return result


def prepare_walsh_head_sections(head, first_tail, slot_count, dyadic_width):
    """Prepare the sign-head construction on a conference panel and two real tails.

    Supply C+iI in fourth-root exponents, with symmetric C and positive
    off-diagonal first row. The first tail is a rectangular exponent array
    with at least a+slot_count rows (the first such rows are used) and real
    entries 0,2. Its selected rows must be orthogonal. The second tail has
    the given power-of-two width. Only the necessary Walsh donor rows are
    constructed. The native rows and all generated rows use exponents 0..3.
    """
    head = _donor(head, "head")
    a = len(head)
    slots = _integer(slot_count, "slot_count")
    b2 = _integer(dyadic_width, "dyadic_width")
    off_diagonal = ~np.eye(a, dtype=bool)
    if (a % 4 != 2 or not np.array_equal(head, head.T) or np.any(np.diag(head) != 1)
            or np.any(head[off_diagonal] % 2) or np.any(head[0, 1:] != 0)):
        raise ValueError("need a symmetric conference panel C+iI with positive border at a = 2 mod 4")
    if slots < 1 or b2 < 1 or b2 & (b2 - 1):
        raise ValueError("slot_count must be positive and dyadic_width a positive power of two")
    rows = a + slots
    first = np.asarray(first_tail)
    if first.ndim != 2 or len(first) < rows or first.shape[1] % 4:
        raise ValueError("the first tail needs a+slot_count rows at a width divisible by four")
    first = first[:rows]
    if first.dtype.kind not in "iu" or not np.all((first == 0) | (first == 2)):
        raise ValueError("the selected first-tail rows must use real exponents 0,2")
    signs = 1 - first.astype(np.int64)
    if not np.array_equal(signs @ signs.T, first.shape[1] * np.eye(rows, dtype=np.int64)):
        raise ValueError("the selected first-tail rows must be orthogonal")

    h = 1 << (rows - 1).bit_length()
    u = b2 // h
    simplex_width = (1 << slots.bit_length()) - 1
    r = (a - 2) // 2
    size = 1 + 3 * a + r
    used = a * simplex_width + slots * size
    if used > u:
        raise ValueError(f"the marker construction needs {used} Walsh levels, only {u} fit")

    # At z=0 program the native B and baseline D entries by column.
    panel = np.zeros((rows, u), dtype=np.uint8)
    simplex = _walsh(slots + 1, simplex_width + 1)[1:, 1:]
    simplex_end = a * simplex_width
    panel[a:, :simplex_end] = np.tile(simplex, a)
    coords = np.arange(a)
    levels = (u - used) // (2 * slots)
    for i in range(slots):
        private = panel[:, simplex_end + i * size:simplex_end + (i + 1) * size]
        # At the two coordinate markers only the first negates B_k.
        private[coords, 1 + 2 * coords] = 2
        # The negative-coordinate flip sees -C_k+e_k in B, and -1 in
        # every D other than its own. The column orientation is by k.
        variable = private[:, 1 + 2 * a:1 + 3 * a]
        variable[:a] = 2 * (head.T == 0)
        variable[a:] = 2
        variable[a + i] = 0
        # The last half of the fixed flips negate all native rows except
        # the border and all earlier auxiliary rows.
        fixed = private[:, 1 + 3 * a + r // 2:]
        fixed[1:a] = 2
        fixed[a:a + i] = 2
        start = used + 2 * i * levels
        panel[a + i, start + 1:start + 2 * levels:2] = 2

    # W_h(s,z) keeps distinct row labels orthogonal at each fixed w.
    dyadic = ((_walsh(rows, h)[:, :, None] + panel[:, None, :]) % 4).reshape(rows, b2)
    tails = np.column_stack((first.astype(np.uint8), dyadic))
    native = np.column_stack((head, tails[:a]))
    native.setflags(write=False)
    tails.setflags(write=False)
    return WalshHeadSections(native, tails[a:], h, u, simplex_width, used)
