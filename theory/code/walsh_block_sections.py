"""Extend prescribed fourth-root heads by phase multiples of Walsh rows."""

from dataclasses import dataclass, field

import numpy as np

from .quaternary_fiber_replacements import _donor, _integer
from .quaternary_fiber_selection import _word
from .quaternary_tail_candidates import _prefix_rows
from .walsh_head_sections import _walsh


@dataclass(frozen=True, eq=False)
class WalshBlockSections:
    """Native rows and independently selectable slots, in fourth-root exponents."""

    native: np.ndarray = field(repr=False)
    block_count: int
    _walsh_rows: np.ndarray = field(repr=False)
    _column_order: np.ndarray = field(repr=False)
    _remainder: np.ndarray = field(repr=False)

    @property
    def slot_count(self):
        return len(self._walsh_rows)

    @property
    def free_block_count(self):
        return self.block_count - len(self.native)

    def row(self, slot, head, block_phases=None):
        """Return one exponent row, with head as its first physical coordinates.

        The first a block multipliers are the specified head exponents.
        block_phases specifies the other g-a multipliers in block order,
        defaulting to zero. All exponents must be integers in 0..3.
        """
        slot = _integer(slot, "slot")
        if not 0 <= slot < self.slot_count:
            raise ValueError("slot is outside the prepared range")
        head = _word(head)
        if len(head) != len(self.native):
            raise ValueError("head length must equal the native donor order")
        if block_phases is None:
            block_phases = (0,) * self.free_block_count
        else:
            block_phases = _word(block_phases)
            if len(block_phases) != self.free_block_count:
                raise ValueError("supply one phase for every block after the head")
        multipliers = np.array(head + block_phases, dtype=np.uint8)
        blocks = (multipliers[:, None] + self._walsh_rows[slot]) % 4
        return np.concatenate((blocks.ravel()[self._column_order], self._remainder[slot]))


def prepare_walsh_block_sections(head_donor, remainder, slot_count, block_count, walsh_width=None):
    """Construct a native frame and slots accepting arbitrary fourth-root heads.

    head_donor is a square quaternary Hadamard matrix of order a. Supply
    at least a+t orthogonal remainder rows of common width R = 2 mod 4.
    Both panels use exponents 0..3. Use g blocks, a multiple of a with
    g >= 2a. The Walsh width L defaults to the least power of two at
    least max(4,t+1). The resulting rows have width g*L+R.

    In block k each native row repeats column k mod a of the head donor.
    Each slot uses a different nonconstant Walsh row with an independent
    scalar per block. The all-positive Walsh coordinates of the first a
    blocks are moved to the front. Remaining block entries keep their
    original (block, Walsh column) order, followed by the remainder.
    """
    donor = _donor(head_donor, "head donor")
    a = len(donor)
    slots = _integer(slot_count, "slot_count")
    blocks = _integer(block_count, "block_count")
    if slots < 1 or blocks < 2 * a or blocks % a:
        raise ValueError("need a positive slot count and a multiple of a of at least 2a blocks")
    if walsh_width is None:
        walsh_width = max(4, 1 << slots.bit_length())
    width = _integer(walsh_width, "walsh_width")
    if width < 4 or width <= slots or width & (width - 1):
        raise ValueError("the Walsh width must be a power of two at least four and greater than t")

    rows, rest_width = _prefix_rows(remainder, None)
    if rest_width % 4 != 2 or len(rows) < a + slots:
        raise ValueError("need at least a+t orthogonal remainder rows at width 2 mod 4")
    rest = np.asarray(rows[:a + slots], dtype=np.uint8)
    first = np.arange(a) * width
    remaining = np.ones(blocks * width, dtype=bool)
    remaining[first] = False
    column_order = np.concatenate((first, np.flatnonzero(remaining)))

    native_blocks = np.repeat(np.tile(donor, (1, blocks // a)), width, axis=1)
    native = np.column_stack((native_blocks[:, column_order], rest[:a]))
    walsh = _walsh(slots + 1, width)[1:]
    for matrix in (native, walsh, column_order, rest):
        matrix.setflags(write=False)
    return WalshBlockSections(native, blocks, walsh, column_order, rest[a:])
