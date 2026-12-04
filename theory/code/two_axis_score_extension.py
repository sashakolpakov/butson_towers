"""Build and verify one additional orthogonal row and column in a Hadamard join."""

from collections import Counter, defaultdict, deque
from dataclasses import dataclass, replace
from math import log
from random import Random

import numpy as np

from .multiscale_anchors import _fill_block
from .partial_sign_absorber import _integer


@dataclass(frozen=True)
class ScoreDeficit:
    """A signed-score bin is too small for the supplied words on this axis."""

    axis: str
    score: int
    required: int
    available: int


@dataclass(frozen=True)
class CornerConflict:
    """The added row and column prescribe different signs at their intersection."""

    row_entry: int
    column_entry: int


@dataclass(frozen=True, eq=False)
class TwoAxisWitness:
    matrix: np.ndarray
    added_index: int
    row_donors: tuple[int, ...]
    column_donors: tuple[int, ...]
    globally_verified_added_lines: bool = False
    margin_failure: str | None = None

    @property
    def verified_indices(self) -> range:
        """Zero-based labels whose row Gram and column Gram were both verified."""
        return range(self.added_index + 1)


def _signs(values):
    if isinstance(values, np.ndarray) and values.dtype.kind in "iu":
        entries = values
    else:
        entries = np.asarray(values, dtype=object)
        if any(_integer(x) not in (-1, 1) for x in entries.flat):
            raise ValueError("expected integer signs")
    if not np.all((entries == 1) | (entries == -1)):
        raise ValueError("expected integer signs")
    return entries.astype(np.int8, copy=False)


def _orthogonal_rows(rows):
    # For sign rows of width n, the exact dot product is n−2·Hamming distance.
    bits = [int.from_bytes(row.tobytes(), "little") for row in np.packbits(rows < 0, axis=1)]
    width = rows.shape[1]
    return all(2 * (bits[i] ^ bits[j]).bit_count() == width
               for i in range(len(bits)) for j in range(i))


def _normalized_donor(values):
    donor = _signs(values)
    if (donor.ndim != 2 or not donor.shape[0] or donor.shape[0] != donor.shape[1]
            or not np.all(donor[0] == 1) or not np.all(donor[:, 0] == 1)
            or not _orthogonal_rows(donor)):
        raise ValueError("expected a normalized square Hadamard donor")
    return donor


def _donors(a, h, k):
    small = _normalized_donor(a)
    rows = _normalized_donor(h)
    columns = rows if k is h else _normalized_donor(k)
    if len(columns) != len(rows) or len(rows) < len(small):
        raise ValueError("the two large donors must have the same order, at least the small order")
    return small, rows, columns


def _word(values, length):
    word = _signs(values)
    if word.shape not in {(length,), (1, length), (length, 1)}:
        raise ValueError("sign word has the wrong dimensions")
    # Dot products against a sign donor have magnitude at most its dimension.
    return word.reshape(length).astype(np.int64)


def _select_rows(scores, targets, axis):
    bins = defaultdict(deque)
    for i, score in enumerate(scores):
        bins[int(score)].append(i)
    for score, required in Counter(map(int, targets)).items():
        available = len(bins[score])
        if required > available:
            return ScoreDeficit(axis, score, required, available)
    return tuple(bins[int(score)].popleft() for score in targets)


def build_two_axis_extension(a, h, k, z, w, y, v) -> TwoAxisWitness | ScoreDeficit | CornerConflict:
    """Return a verified square witness or a conflict for these particular words.

    The small donor is A, and H,K are normalized large donors of equal order.
    The new row is (zᵀ,−yᵀ) and the new column is (w;−v). The first
    order(A)+1 lines on each axis are mutually perpendicular. A signed
    margin fill then makes each added line perpendicular to every other line
    on its axis when feasible. The builder accepts words of either parity.
    """
    a, h, k = _donors(a, h, k)
    small, large = len(a), len(h)
    z, w = _word(z, small), _word(w, small)
    y, v = _word(y, large), _word(v, large)
    if y[0] != v[0]:
        return CornerConflict(-int(y[0]), -int(v[0]))
    return _assemble(a, h, k, z, w, y, v)


def _assemble(a, h, k, z, w, y, v):
    small, large = len(a), len(h)
    row_donors = _select_rows(h @ y, w * (a @ z), "row")
    if isinstance(row_donors, ScoreDeficit):
        return row_donors
    column_donors = _select_rows(k @ v, z * (a.T @ w), "column")
    if isinstance(column_donors, ScoreDeficit):
        return column_donors

    square = np.ones((small + large, small + large), dtype=np.int8)
    square[:small, :small] = a
    square[:small, small:] = w[:, None] * h[list(row_donors)]
    square[small:, :small] = (z[:, None] * k[list(column_donors)]).T
    square[small, small:] = -y
    square[small:, small] = -v
    if not np.array_equal(square[small, :small], z) or not np.array_equal(square[:small, small], w):
        raise ArithmeticError("a donor panel failed to reproduce its marked head")
    square.setflags(write=False)
    return finish_two_axis_margins(TwoAxisWitness(square, small, row_donors, column_donors))


def finish_two_axis_margins(witness):
    """Refill only the unmarked corner to make both added lines globally orthogonal.

    In F=diag(v)Zdiag(y) the marked border is constant −y[0]. The remaining
    signed row and column sums therefore specify an ordinary binary degree
    problem. Bipartite Havel–Hakimi realizes it whenever it is feasible.
    An infeasible request retains the supplied square and records the reason
    in margin_failure. The input matrix is never modified.
    """
    if not isinstance(witness, TwoAxisWitness):
        raise ValueError("expected a two-axis sign witness")
    matrix = _signs(witness.matrix)
    a = _integer(witness.added_index)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not 0 < a < len(matrix):
        raise ValueError("invalid square or added index")
    if not _orthogonal_rows(matrix[:a + 1]) or not _orthogonal_rows(matrix[:, :a + 1].T):
        raise ValueError("the supplied native and added sign lines must have orthogonal Grams")

    z = matrix[a, :a].astype(np.int64)
    w = matrix[:a, a].astype(np.int64)
    y = -matrix[a, a:].astype(np.int64)
    v = -matrix[a:, a].astype(np.int64)
    row_margins = v[1:] * (matrix[a + 1:, :a] @ z) + y[0]
    column_margins = y[1:] * (matrix[:a, a + 1:].T @ w) + y[0]
    side = len(y) - 1
    if row_margins.sum() != column_margins.sum():
        failure = "the two signed margin totals differ"
    elif np.any((side + row_margins) % 2) or np.any((side + column_margins) % 2):
        failure = "a signed margin has the wrong parity"
    else:
        try:
            core = _fill_block(row_margins, column_margins)
        except ValueError as exc:
            failure = str(exc)
        else:
            # Both indices in this block exceed the added index. Every entry
            # of every previously verified row and column is therefore kept.
            result = matrix.copy()
            result[a + 1:, a + 1:] = v[1:, None] * core * y[None, 1:]
            target = np.zeros(len(matrix), dtype=np.int64)
            target[a] = len(matrix)
            if (not np.array_equal(result @ result[a, :].astype(np.int64), target)
                    or not np.array_equal(result.T @ result[:, a].astype(np.int64), target)):
                raise ArithmeticError("signed margin fill failed its global row or column check")
            result.setflags(write=False)
            return replace(witness, matrix=result, globally_verified_added_lines=True, margin_failure=None)
    return replace(witness, globally_verified_added_lines=False, margin_failure=failure)


def _sqrt_coin(numerator, denominator, rng):
    """Compare uniform random binary digits to sqrt(numerator/denominator)."""
    prefix, scale = 0, 1
    while True:
        prefix = (prefix << 32) + rng.getrandbits(32)
        scale <<= 32
        boundary = numerator * scale**2
        if (prefix + 1)**2 * denominator <= boundary:
            return True
        if prefix**2 * denominator >= boundary:
            return False


def sample_planted_suffix(donor, small_order, *, first_sign=None, marked_count=None,
                          planting_energy=None, rng=None):
    """Sample one odd suffix of the planted construction, optionally fixing its first sign.

    One planting attempt is made. None means its proposed means exceed 1/2 in
    absolute value. Product signs and odd-parity conditioning are exact given
    an rng with fair getrandbits (such as random.Random). For two suffixes
    the same prescribed first sign makes the shared corner consistent.
    planting_energy is the sum of the squared coordinate means before
    conditioning. It defaults to the order gap and can be any integer from
    one through that gap. The default marked_count uses the chosen energy.
    """
    return _draw_suffix(_normalized_donor(donor), _integer(small_order), first_sign, marked_count,
                        planting_energy, Random() if rng is None else rng)


def _draw_suffix(donor, small, first_sign, marked_count, planting_energy, rng):
    large = len(donor)
    if large % 4 or not 0 < small < large:
        raise ValueError("sampling requires a positive smaller order and a large order divisible by four")
    gap = large - small
    energy = gap if planting_energy is None else _integer(planting_energy)
    if not 1 <= energy <= gap:
        raise ValueError("planting_energy must be between one and the order gap")
    count = max(1, int(energy / (8 * log(large)))) if marked_count is None else _integer(marked_count)
    if not 1 <= count <= large:
        raise ValueError("marked_count must be between one and the donor order")
    if first_sign is not None and _integer(first_sign) not in (-1, 1):
        raise ValueError("first_sign must be an integer sign")
    weights = np.array([(j + 1) * (1 if rng.getrandbits(1) else -1)
                        for j in range(count)], dtype=np.int64)
    coefficients = weights @ donor[:count]
    denominator = large * (count * (count + 1) * (2 * count + 1) // 6)
    # The signed mean has square energy*coefficient²/denominator.
    if 4 * energy * int(np.max(np.abs(coefficients)))**2 > denominator:
        return None
    while True:
        word = []
        for j, coefficient in enumerate(coefficients):
            if j == 0 and first_sign is not None:
                word.append(int(first_sign))
                continue
            value = 1 if rng.getrandbits(1) else -1
            coefficient = int(coefficient)
            if (value * coefficient < 0
                    and _sqrt_coin(energy * coefficient**2, denominator, rng)):
                value = -value
            word.append(value)
        if word.count(-1) % 2:
            return tuple(word)


def _odd_head(length, rng):
    # The first length−1 bits determine a unique final bit for odd weight.
    signs = [1 if rng.getrandbits(1) else -1 for _ in range(length - 1)]
    signs.append(1 if signs.count(-1) % 2 else -1)
    return np.array(signs, dtype=np.int64)


def sample_two_axis_extension(a, h, k, *, planting_energy=None,
                              rng=None) -> TwoAxisWitness | ScoreDeficit | None:
    """Run one donor trial with independent uniform odd heads and planted suffixes.

    Each suffix has odd weight and first sign +1. None means one planting
    exceeded the bias cap. ScoreDeficit reports the signed inventory shortage
    for this draw. TwoAxisWitness contains the square and its verified lines.
    planting_energy is applied independently to both suffixes and defaults
    to the full order gap.
    """
    a, h, k = _donors(a, h, k)
    if len(a) % 4 or len(a) >= len(h):
        raise ValueError("the sampled join requires a smaller donor of order divisible by four")
    if rng is None:
        rng = Random()
    z, w = _odd_head(len(a), rng), _odd_head(len(a), rng)
    y = _draw_suffix(h, len(a), 1, None, planting_energy, rng)
    if y is None:
        return None
    v = _draw_suffix(k, len(a), 1, None, planting_energy, rng)
    if v is None:
        return None
    return _assemble(a, h, k, z, w, np.array(y, dtype=np.int64), np.array(v, dtype=np.int64))
