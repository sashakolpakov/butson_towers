"""Solve the four-character sign section of a dephased deficiency-three frame."""

from dataclasses import dataclass
from itertools import combinations
from operator import index

from .cyclic_support_parity import AffineBits, _affine
from .quaternary_fiber_selection import _word


def _parity(bits):
    return bits.bit_count() & 1


_CHARACTERS = tuple(tuple(1 - 2 * _parity(d & k) for k in range(4)) for d in range(4))


def _restrict(space, coefficient, target):
    """Intersect an affine space with one binary equation."""
    wrong = _parity(coefficient & space.particular) ^ target
    pivot = next((v for v in space.basis if _parity(coefficient & v)), None)
    if pivot is None:
        return None if wrong else space
    basis = tuple(v ^ pivot if _parity(coefficient & v) else v
                  for v in space.basis if v != pivot)
    return AffineBits(space.particular ^ (pivot if wrong else 0), basis)


def _avoid(space, forbidden):
    """Split a violated two-bit prohibition into two disjoint affine spaces."""
    pending = [space]
    while pending:
        space = pending.pop()
        x = space.particular
        for low, high, value in forbidden:
            if _parity(low & x) + 2 * _parity(high & x) == value:
                break
        else:
            return x
        low_bit = value & 1
        high_bit = value >> 1
        different = _restrict(space, low, 1 ^ low_bit)
        same = _restrict(space, low, low_bit)
        if same is not None:
            other = _restrict(same, high, 1 ^ high_bit)
            if other is not None:
                pending.append(other)
        if different is not None:
            pending.append(different)
    return None


@dataclass(frozen=True)
class ParitySection:
    """The four column cells and exact allowed differences for each row pair.

    Labels and character choices use the integers 0,1,2,3 as two-bit
    vectors. In pair_masks, bit d permits difference d. Pairs follow
    combinations(range(len(base)), 2). A basis change only relabels them.
    """

    base: tuple[tuple[int, ...], ...]
    cell_labels: tuple[int, ...]
    cell_sizes: tuple[int, ...]
    pair_masks: tuple[int, ...]

    @property
    def allowed_difference_counts(self):
        """Number of row pairs admitting exactly k differences, indexed by k."""
        counts = [0] * 5
        for mask in self.pair_masks:
            counts[mask.bit_count()] += 1
        return tuple(counts)

    def solve(self, fixed_prefix=1):
        """Return corrected exponent rows, or None if this section is infeasible.

        The first fixed_prefix rows keep their signs. Every other row
        receives one binary character of the column labels. The support
        and all phases on the first column stay fixed.
        """
        try:
            fixed = index(fixed_prefix)
        except TypeError as exc:
            raise ValueError("fixed_prefix must be a row count") from exc
        count = len(self.base)
        if not 1 <= fixed <= count:
            raise ValueError("fixed_prefix must lie between one and the number of rows")
        if 0 in self.pair_masks:
            return None
        if all(mask & 1 for mask in self.pair_masks):
            return self.base
        row_bits = [0] * fixed + [1 << (2 * k) for k in range(count - fixed)]
        equations = []
        forbidden = []
        for (i, j), mask in zip(combinations(range(count), 2), self.pair_masks):
            if j < fixed:
                if not mask & 1:
                    return None
                continue
            number = mask.bit_count()
            low = row_bits[i] ^ row_bits[j]
            high = low << 1
            if number == 3:
                forbidden.append((low, high, (15 ^ mask).bit_length() - 1))
                continue
            if number == 1:
                allowed = mask.bit_length() - 1
                equations.extend(((low, allowed & 1), (high, allowed >> 1)))
                continue
            # Two allowed vectors form an affine line with a unique normal.
            d, e = (k for k in range(4) if mask & (1 << k))
            normal = ((d ^ e) >> 1) | (((d ^ e) & 1) << 1)
            coefficient = (low if normal & 1 else 0) ^ (high if normal & 2 else 0)
            equations.append((coefficient, _parity(normal & d)))
        space = _affine(2 * (count - fixed), equations)
        if space is None:
            return None
        assignment = _avoid(space, forbidden)
        if assignment is None:
            return None
        corrected = list(self.base[:fixed])
        for k, row in enumerate(self.base[fixed:]):
            character = (assignment >> (2 * k)) & 3
            corrected.append(tuple(e ^ (2 * _parity(character & label))
                                   for e, label in zip(row, self.cell_labels)))
        return tuple(corrected)


def prepare_parity_section(base):
    """Inspect N−3 dephased quaternary rows at width N = 2 mod 4, N >= 6.

    Entries are fourth-root exponents. On the N−1 nonfirst columns, the
    N−4 nonfirst imaginary masks must have binary Gram I+J. Initial
    row orthogonality is optional. The first column belongs to cell 00.
    """
    try:
        base = tuple(_word(row) for row in base)
    except TypeError as exc:
        raise ValueError("base must be a rectangular array of exponent rows") from exc
    n = len(base[0]) if base else 0
    if n < 6 or n % 4 != 2 or len(base) != n - 3 or any(len(row) != n for row in base):
        raise ValueError("need N-3 rows of width N = 2 mod 4, with N >= 6")
    if any(base[0]) or any(row[0] for row in base):
        raise ValueError("the first row and first column must have exponent zero")
    imag = [sum((e & 1) << j for j, e in enumerate(row)) for row in base]
    negative = [sum((e >> 1) << j for j, e in enumerate(row)) for row in base]
    if (any(_parity(a) for a in imag[1:])
            or any(not _parity(a & b) for a, b in combinations(imag[1:], 2))):
        raise ValueError("imaginary masks of nonfirst rows must have binary Gram I+J")

    # The nonfirst masks span a nondegenerate alternating subspace. The
    # odd all-ones vector is orthogonal to it, leaving a symplectic plane.
    ones = (1 << (n - 1)) - 1
    equations = [(ones, 0)] + [(a >> 1, 0) for a in imag[1:]]
    perpendicular = _affine(n - 1, equations)
    u, v = (bits << 1 for bits in perpendicular.basis)
    labels = tuple(((u >> j) & 1) + 2 * ((v >> j) & 1) for j in range(n))
    cells = tuple(sum(1 << j for j, label in enumerate(labels) if label == k) for k in range(4))
    sizes = tuple(cell.bit_count() for cell in cells)
    if not all(size & 1 for size in sizes):
        raise ArithmeticError("symplectic column cells must have odd sizes")

    pair_masks = []
    for i, j in combinations(range(len(base)), 2):
        # Binary subtraction of exponents gives the low and high bits
        # of each entry in row_i times conjugate(row_j).
        axis = imag[i] ^ imag[j]
        sign = negative[i] ^ negative[j] ^ (~imag[i] & imag[j])
        real, imaginary = [], []
        for cell in cells:
            for part, sites in ((real, cell & ~axis), (imaginary, cell & axis)):
                part.append(sites.bit_count() - 2 * (sites & sign).bit_count())
        allowed = 0
        for d, weights in enumerate(_CHARACTERS):
            if all(sum(x * w for x, w in zip(part, weights)) == 0 for part in (real, imaginary)):
                allowed |= 1 << d
        # If all four Fourier values vanished, each cell sum would be zero,
        # which is impossible for an odd number of fourth roots.
        pair_masks.append(allowed)
    return ParitySection(base, labels, sizes, tuple(pair_masks))
