"""Find tight fourth-root panels from four banks of orthogonal physical rows."""

from dataclasses import dataclass
from itertools import combinations, product
from operator import index

import numpy as np

from .modular_goethals_seidel import _pack_signs
from .quaternary_fiber_selection import _word


_PAIRS = tuple(combinations(range(4), 2))


@dataclass(frozen=True)
class BankPairProfile:
    width: int
    bank_indices: tuple[int, int]
    odd_grid_copies: int
    cross_energy: int
    required_cross_energy: int | None
    dephased_mask_rank: int | None
    required_mask_rank: int | None

    @property
    def predicted_eigenvalues(self):
        """Unscaled pair-Gram eigenvalues, sorted with multiplicity, or None."""
        k = self.odd_grid_copies
        if not 0 <= k <= 2:
            return None
        return tuple(value for low in range(0, 2 * self.width, 4)
                     for value in (low,) * (2 - k) + (low + 2,) * k)

    @property
    def passes(self):
        return (self.cross_energy == self.required_cross_energy
                and self.dephased_mask_rank == self.required_mask_rank)


@dataclass(frozen=True)
class FourBankProfile:
    width: int
    bank_heights: tuple[int, ...]
    pairs: tuple[BankPairProfile, ...]

    @property
    def certifies_tight_panel(self):
        """Joint pair energies certify the column Gram of the supplied panel."""
        return all(pair.passes for pair in self.pairs)


@dataclass(frozen=True)
class TightPanelMatch:
    library_indices: tuple[int, ...]
    banks: tuple[tuple[tuple[int, ...], ...], ...]
    profile: FourBankProfile


@dataclass(frozen=True)
class _Bank:
    words: tuple
    packed: tuple


def _norm_squared(left, right, width):
    # Multiplication by 1+i turns each phase into two signs. The two
    # Hamming-distance differences give the unscaled Gaussian row score.
    a, b = left
    c, d = right
    real = width - (a ^ c).bit_count() - (b ^ d).bit_count()
    imag = (a ^ d).bit_count() - (b ^ c).bit_count()
    return real * real + imag * imag


def _check_width(width):
    try:
        width = index(width)
    except TypeError as exc:
        raise ValueError('the common width must be an integer') from exc
    if width < 2 or width % 2:
        raise ValueError('the common width must be positive and even')
    return width


def _read_bank(rows, width):
    if hasattr(rows, 'shape'):
        if len(rows.shape) != 2:
            raise ValueError('a bank must be a two-dimensional array of rows')
        array_width = _check_width(rows.shape[1])
        if width is not None and width != array_width:
            raise ValueError('all banks must have the same width')
        width = array_width
    words = []
    for row in rows:
        if isinstance(row, str):
            if any(c not in '0123' for c in row):
                raise ValueError('a compact row must contain only the digits 0..3')
            row = map(int, row)
        word = _word(row)
        if width is None:
            width = _check_width(len(word))
        if len(word) != width:
            raise ValueError('all rows must have the same width')
        words.append(word)
    if not words:
        return _Bank((), ()), width
    phases = np.array(words, dtype=np.uint8)
    packed = tuple(zip(_pack_signs((phases == 1) | (phases == 2)),
                       _pack_signs(phases >= 2)))
    if any(_norm_squared(u, v, width) for u, v in combinations(packed, 2)):
        raise ValueError('rows in each bank must be mutually orthogonal')
    return _Bank(tuple(words), packed), width


def _mask_rank(rows, width):
    first = rows[0][0] ^ rows[0][1]
    full = (1 << width) - 1
    basis = {}
    for a, b in rows[1:]:
        mask = a ^ b ^ first
        if mask & 1:
            mask ^= full
        while mask:
            pivot = mask.bit_length()
            if pivot not in basis:
                basis[pivot] = mask
                break
            mask ^= basis[pivot]
    return len(basis)


def _pair_profile(first, second, width, indices):
    s = width // 2
    copies = len(first) + len(second) - (width - 2)
    energy = sum(_norm_squared(left, right, width) for left in first for right in second)
    required = None
    if 0 <= copies <= 2:
        required = 4 * s * (s - 1) * (s - 2) // 3 + 2 * s * (s - 1) * copies
    mask_rank = _mask_rank(first + second, width) if copies == 2 else None
    return BankPairProfile(width, indices, copies, energy, required, mask_rank,
                           width - 2 if copies == 2 else None)


def screen_quaternary_four_banks(banks, *, width=None):
    """Test one ordered panel of 2w−2 rows in four internally orthogonal banks.

    Each physical row is a sequence of exponents in 0..3 or a compact string
    of their digits; banks may be empty. For a pair with k odd grid copies,
    the predicted eigenvalues of its unscaled column Gram are 2,6,...,2w−2
    with multiplicity k and 0,4,...,2w−4 with multiplicity 2−k for each.
    A value of k outside 0..2 rejects the pair. The measured cross energy is
    the sum of squared absolute inner products over all cross-bank row pairs.

    Each pair test is necessary. Together they are equivalent to a tight
    column Gram. They do not establish a fourth-root completion to a square.
    """
    banks = tuple(banks)
    if len(banks) != 4:
        raise ValueError('expected four banks')
    width = None if width is None else _check_width(width)
    prepared = []
    for bank in banks:
        parsed, width = _read_bank(bank, width)
        prepared.append(parsed.packed)
    heights = tuple(map(len, prepared))
    if width is None or sum(heights) != 2 * width - 2:
        raise ValueError('the four bank heights must sum to 2w−2')
    pairs = tuple(_pair_profile(prepared[i], prepared[j], width, (i, j)) for i, j in _PAIRS)
    return FourBankProfile(width, heights, pairs)


def find_tight_four_bank_panels(libraries, *, width=None):
    """Yield every tight panel choosing one physical bank from each finite library.

    The four libraries may offer varying bank heights. Compatible pairs are
    tested once, then four-cliques are enumerated by intersecting neighbor sets.
    Results carry the four zero-based library indices, literal exponent rows,
    and exact integer pair evidence. An empty result concerns these libraries.
    """
    libraries = tuple(libraries)
    if len(libraries) != 4:
        raise ValueError('expected four bank libraries')
    width = None if width is None else _check_width(width)
    prepared = []
    for library in libraries:
        candidates = []
        for bank in library:
            parsed, width = _read_bank(bank, width)
            candidates.append(parsed)
        prepared.append(candidates)
    if not all(prepared) or width is None:
        return

    adjacent = {}
    for i, j in _PAIRS:
        neighbors = [{} for _ in prepared[i]]
        for a, b in product(range(len(prepared[i])), range(len(prepared[j]))):
            left, right = prepared[i][a].packed, prepared[j][b].packed
            if not width - 2 <= len(left) + len(right) <= width:
                continue
            pair = _pair_profile(left, right, width, (i, j))
            if pair.passes:
                neighbors[a][b] = pair
        if not any(neighbors):
            return
        adjacent[i, j] = neighbors

    for a, neighbors in enumerate(adjacent[0, 1]):
        for b in neighbors:
            for c in sorted(adjacent[0, 2][a].keys() & adjacent[1, 2][b].keys()):
                fourth = adjacent[0, 3][a].keys() & adjacent[1, 3][b].keys() & adjacent[2, 3][c].keys()
                for d in sorted(fourth):
                    chosen = (a, b, c, d)
                    words = tuple(prepared[i][k].words for i, k in enumerate(chosen))
                    heights = tuple(map(len, words))
                    if sum(heights) == 2 * width - 2:
                        pairs = tuple(adjacent[i, j][chosen[i]][chosen[j]] for i, j in _PAIRS)
                        yield TightPanelMatch(chosen, words, FourBankProfile(width, heights, pairs))
