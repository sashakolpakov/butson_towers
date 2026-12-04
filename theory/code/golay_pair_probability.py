"""Implicit full-rank sign matrices of order 2qm with sparse row and column Grams.

The q Walsh columns label two-dimensional planes, each carrying a binary
Golay filter of length 2^a 10^b. The Goethals-Seidel variant retains a
hyperplane of the Walsh coefficients at the same order. For either
construction both Grams agree and every label has the same failed degree.
"""

from bisect import bisect_right
from collections.abc import Iterator
from dataclasses import dataclass, field
from fractions import Fraction
from heapq import heapify, heappop, heappush
from itertools import accumulate

from .symmetric_hadamard_orders import GOLAY_TEN, GOLAY_TWO, greedy_lengths


def _dyadic(value: int) -> bool:
    return isinstance(value, int) and value > 0 and value & (value - 1) == 0


def _golay_length(value: int) -> bool:
    if not isinstance(value, int) or value < 1:
        return False
    while value % 10 == 0:
        value //= 10
    return _dyadic(value)


def default_chunks(m: int, q: int) -> tuple[tuple[int, int], ...]:
    """Write m as q positive terms bL, with Golay b and L at most 4 m^(1/q).

    Prefer single copies when the mixed-length greedy or binary expansion fits.
    Otherwise use dyadic places spread evenly across the bit length of m.
    """
    if not _dyadic(q) or not isinstance(m, int) or m < q:
        raise ValueError("q must be a power of two and m must be an integer at least q")
    lengths = greedy_lengths(m)
    if len(lengths) <= q:
        chunks = [(b, 1) for b in lengths]
    elif m.bit_count() <= q:
        rest = m
        chunks = []
        while rest:
            place = rest & -rest
            chunks.append((place, 1))
            rest -= place
    else:
        # Successive places have ratio at most 2^ceil(floor(log2 m)/q).
        exponent = m.bit_length() - 1
        rest = m
        chunks = []
        for j in reversed(range(q)):
            place = 1 << (exponent * j // q)
            digit, rest = divmod(rest, place)
            if digit:
                chunks.append((place, digit))

    # A term with bL > 1 can always be split without increasing the largest L.
    pending = [(-b * copies, b, copies) for b, copies in chunks]
    heapify(pending)
    while len(pending) < q:
        _, b, copies = heappop(pending)
        if copies > 1:
            left = copies // 2
            parts = ((b, left), (b, copies - left))
        elif _golay_length(b // 2):
            parts = ((b // 2, 1), (b // 2, 1))
        else:
            # A pure power of ten splits as (2 + 8) times the previous power.
            unit = b // 10
            parts = ((2 * unit, 1), (8 * unit, 1))
        for length, count in parts:
            heappush(pending, (-length * count, length, count))
    return tuple((b, copies) for _, b, copies in sorted(pending))


def positive_radix_chunks(m: int, q: int) -> tuple[tuple[int, int], ...]:
    """Use q positive digits with disjoint positive repetition lags.

    Reserve one copy at every place before expanding the remainder. This
    makes (L_j - 1) b_j smaller than b_{j+1}, even across repeated places.
    """
    if not _dyadic(q) or not isinstance(m, int) or m < q:
        raise ValueError("q must be a power of two and m must be an integer at least q")
    exponent = m.bit_length() - 1
    while True:
        places = [1 << (exponent * j // q) for j in range(q)]
        remainder = m - sum(places)
        if remainder >= 0:
            break
        exponent -= 1
    chunks = []
    for place in reversed(places):
        digit, remainder = divmod(remainder, place)
        chunks.append((place, digit + 1))
    return tuple(reversed(chunks))


def _walsh_sign(mask: int, channel: int) -> int:
    return 1 - 2 * ((mask & channel).bit_count() % 2)


def _mixed_golay_tap(length: int, tap: int) -> tuple[int, int]:
    """Read the existing Turyn product at one index, least significant digit first."""
    a, b = 1, 1
    for base, (c, d) in ((10, GOLAY_TEN), (2, GOLAY_TWO)):
        while length % base == 0:
            length //= base
            tap, j = divmod(tap, base)
            # In turyn_product exactly one of (a+b)/2 and (a-b)/2 is nonzero.
            if a == b:
                a, b = a * c[j], a * d[j]
            else:
                a, b = a * d[-1-j], -a * c[-1-j]
    return a, b


def _filter_entry(b: int, tap: int, row: int, col: int) -> int:
    """One coefficient of [[P,Q],[-reverse(Q),reverse(P)]] of a supported length."""
    if row:
        tap = b - 1 - tap
    if _dyadic(b):
        # Rudin-Shapiro P counts adjacent 11s. Q reverses P's upper-half signs.
        negative = (tap & (tap >> 1)).bit_count()
        if row ^ col and 2 * tap >= b:
            negative += 1
        sign = 1 - 2 * (negative % 2)
    else:
        sign = _mixed_golay_tap(b, tap)[row ^ col]
    return -sign if row and not col else sign


def _walsh_transform(values: list[int]) -> None:
    step = 1
    while step < len(values):
        for start in range(0, len(values), 2 * step):
            for i in range(start, start + step):
                a, b = values[i], values[i + step]
                values[i], values[i + step] = a + b, a - b
        step *= 2


def _repeat_correlations(copies: int, profile: str) -> Iterator[tuple[int, int]]:
    """Positive aperiodic lags and their signed correlations."""
    if profile == "skew":
        half = copies // 2
        last = 1 - 2 * (half % 2)
        # Mirror skew cancels odd lags. At an even lag past the midpoint
        # the overlap is an odd alternating run ending at the final sign.
        for shift in range(2, copies, 2):
            yield shift, copies - 2 * shift if shift <= half else last
    else:
        for shift in range(1, copies):
            # Only the pair meeting the flipped final sign disagrees.
            yield shift, copies - shift - 2


@dataclass(frozen=True)
class GolaySignMatrix:
    """One filter per Walsh plane, with endpoint or mirror-skew repetition signs."""

    chunks: tuple[tuple[int, int], ...]
    repetition_profile: str = field(default="endpoint", kw_only=True)
    _ends: tuple[int, ...] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if self.repetition_profile not in ("endpoint", "skew"):
            raise ValueError("repetition_profile must be 'endpoint' or 'skew'")
        chunks = []
        for b, copies in self.chunks:
            if not _golay_length(b) or not isinstance(copies, int) or copies < 1:
                raise ValueError("each chunk needs a length 2^a 10^b and a positive copy count")
            if self.repetition_profile == "skew":
                factor = copies & -copies
            else:
                factor = 2 if copies == 2 else 1
            chunks.append((b * factor, copies // factor))
        if not _dyadic(len(chunks)):
            raise ValueError("the number of chunks must be a positive power of two")
        object.__setattr__(self, "chunks", tuple(chunks))
        object.__setattr__(self, "_ends", tuple(accumulate(b * count for b, count in chunks)))

    @classmethod
    def from_parameters(cls, m: int, q: int, *,
                        repetition_profile: str = "endpoint") -> "GolaySignMatrix":
        """Use the mixed single-copy expansion when it fits, or the dyadic schedule."""
        return cls(default_chunks(m, q), repetition_profile=repetition_profile)

    @property
    def q(self) -> int:
        return len(self.chunks)

    @property
    def m(self) -> int:
        return self._ends[-1]

    @property
    def order(self) -> int:
        return 2 * self.q * self.m

    def _tap_at(self, time: int) -> tuple[int, int, int, int]:
        """Return channel, filter length, tap index and repetition sign."""
        channel = bisect_right(self._ends, time)
        start = self._ends[channel - 1] if channel else 0
        length, copies = self.chunks[channel]
        copy, tap = divmod(time - start, length)
        if self.repetition_profile == "skew":
            right_offset = max(0, copy - copies // 2)
            repeat_sign = 1 - 2 * (right_offset % 2)
        else:
            repeat_sign = -1 if copies >= 3 and copy == copies - 1 else 1
        return channel, length, tap, repeat_sign

    def entry(self, row: int, col: int) -> int:
        """Return one sign. Coordinates are ordered by time, Walsh label, then bit."""
        if not (0 <= row < self.order and 0 <= col < self.order):
            raise IndexError("row and column must be zero-based indices below the order")
        row_time, row_coord = divmod(row, 2 * self.q)
        col_time, col_coord = divmod(col, 2 * self.q)
        lag = (col_time - row_time) % self.m
        channel, b, tap, repeat_sign = self._tap_at(lag)
        sign = _walsh_sign((row_coord ^ col_coord) >> 1, channel)
        return repeat_sign * sign * _filter_entry(b, tap, row_coord & 1, col_coord & 1)

    def _walsh_gram_rows(self) -> Iterator[tuple[int, list[int]]]:
        """Yield the Walsh Gram coefficients divided by 2q at each occupied lag."""
        by_lag = {}
        for channel, (b, copies) in enumerate(self.chunks):
            by_lag.setdefault(0, {})[channel] = b * copies
            for shift, correlation in _repeat_correlations(copies, self.repetition_profile):
                weight = b * correlation
                if weight:
                    for lag in (b * shift % self.m, -b * shift % self.m):
                        weights = by_lag.setdefault(lag, {})
                        weights[channel] = weights.get(channel, 0) + weight
        for lag, weights in by_lag.items():
            values = [0] * self.q
            for channel, weight in weights.items():
                values[channel] = weight
            _walsh_transform(values)
            yield lag, values

    def failed_partners(self) -> int:
        """Count all nonorthogonal partners of one label, excluding itself."""
        return sum(value != 0 for _, values in self._walsh_gram_rows()
                   for value in values) - 1

    def gram_defect_energy(self) -> int:
        """Return the squared Frobenius norm of XX^T - nI, also that of X^TX - nI."""
        squares = sum(value * value for _, values in self._walsh_gram_rows()
                      for value in values)
        return self.order * (2 * self.q) ** 2 * (squares - self.m ** 2)

    def pair_failure_probability(self) -> Fraction:
        """Probability for a uniform pair of distinct rows, or of distinct columns."""
        return Fraction(self.failed_partners(), self.order - 1)


# With group matrices A[g,h] = a(h-g), the diagonal GS blocks use the
# difference, the first row/column uses minus the sum, and the other
# off-diagonal blocks use the sum. The sequence index is row XOR column.
_GS_SIGNS = ((1, 1, 1, 1), (-1, 1, 1, -1),
             (-1, -1, 1, 1), (-1, 1, -1, 1))


@dataclass(frozen=True)
class GolayGoethalsSeidelMatrix(GolaySignMatrix):
    """Four sign sequences on C_m times the binary hyperplane orthogonal to direction.

    A nonzero direction pairs each channel with its translate by that mask.
    The default selects the fewest failed partners, then the least Gram
    energy among ties. The full sign square and both counts use this choice.
    """

    direction: int | None = None
    retained_masks: tuple[int, ...] = field(init=False, repr=False)
    _pivot: int = field(init=False, repr=False)
    _degree: int = field(init=False, repr=False)
    _energy: int = field(init=False, repr=False)

    def __post_init__(self) -> None:
        super().__post_init__()
        q = self.q
        if q < 2:
            raise ValueError("the Goethals-Seidel construction requires at least two channels")
        direction = self.direction
        if direction is not None and (not isinstance(direction, int) or not 0 < direction < q):
            raise ValueError("direction must be a nonzero Walsh mask smaller than q")

        degrees = [0] * q
        squares = [0] * q
        for _, values in self._walsh_gram_rows():
            for mask, value in enumerate(values):
                degrees[mask] += value != 0
                squares[mask] += value * value
        degrees[0] -= 1
        squares[0] -= self.m ** 2

        if direction is None:
            # The total on a hyperplane is (total + Walsh[direction])/2.
            walsh_degrees = degrees.copy()
            walsh_squares = squares.copy()
            _walsh_transform(walsh_degrees)
            _walsh_transform(walsh_squares)
            direction = min(range(1, q), key=lambda t: (walsh_degrees[t], walsh_squares[t], t))
        retained = tuple(mask for mask in range(q) if _walsh_sign(mask, direction) == 1)
        object.__setattr__(self, "direction", direction)
        object.__setattr__(self, "retained_masks", retained)
        object.__setattr__(self, "_pivot", direction & -direction)
        object.__setattr__(self, "_degree", sum(degrees[mask] for mask in retained))
        energy = self.order * (2 * q) ** 2 * sum(squares[mask] for mask in retained)
        object.__setattr__(self, "_energy", energy)

    @classmethod
    def from_parameters(cls, m: int, q: int = 4, direction: int | None = None, *,
                        repetition_profile: str = "endpoint") -> "GolayGoethalsSeidelMatrix":
        """Build a positive-radix candidate at order 2qm (at order 8m by default)."""
        return cls(positive_radix_chunks(m, q), direction, repetition_profile=repetition_profile)

    def entry(self, row: int, col: int) -> int:
        """Return one sign, indexing by GS block, cyclic time, then retained mask."""
        if not (0 <= row < self.order and 0 <= col < self.order):
            raise IndexError("row and column must be zero-based indices below the order")
        width = len(self.retained_masks)
        row_block, row_group = divmod(row, self.m * width)
        col_block, col_group = divmod(col, self.m * width)
        row_time, row_aux = divmod(row_group, width)
        col_time, col_aux = divmod(col_group, width)
        if row_block == col_block:
            time = col_time - row_time
        elif row_block == 0 or col_block == 0:
            time = -col_time - row_time
        else:
            time = col_time + row_time
        time %= self.m
        mask = self.retained_masks[col_aux] ^ self.retained_masks[row_aux]
        channel, b, tap, repeat_sign = self._tap_at(time)
        sequence = row_block ^ col_block
        sign = _GS_SIGNS[row_block][col_block] * _walsh_sign(mask, channel)
        # Channels in the same pair give (P,P,Q,Q) and (P,-P,Q,-Q).
        if sequence & 1 and channel & self._pivot:
            sign = -sign
        return repeat_sign * sign * _filter_entry(b, tap, 0, sequence >> 1)

    def failed_partners(self) -> int:
        return self._degree

    def gram_defect_energy(self) -> int:
        return self._energy
