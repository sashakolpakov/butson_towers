"""Exact FIR matrix on binary words from anticommuting Laurent-polynomial blocks."""

from collections import Counter
from dataclasses import dataclass


def check_complementary(words, *, disjoint=False, equal_lengths=True):
    """Check the alphabet, support and every aperiodic coefficient with integer bitsets."""
    if not len(words) or any(len(word) == 0 for word in words):
        raise ValueError("expected nonempty words")
    length = max(map(len, words))
    correlations = [0] * length
    occupied = 0
    alphabet = (-1, 0, 1) if disjoint else (-1, 1)
    for word in words:
        if ((equal_lengths or disjoint) and len(word) != length) or any(x not in alphabet for x in word):
            raise ValueError("word lengths or entry alphabet are invalid")
        # Pack in big endian. Simultaneously reversing both words preserves autocorrelation.
        support = int("".join("1" if x else "0" for x in word), 2)
        minus = int("".join("1" if x == -1 else "0" for x in word), 2)
        if disjoint and occupied & support:
            raise ValueError("the ternary words overlap")
        occupied |= support
        for lag in range(1, len(word)):
            shared = support & (support >> lag)
            mismatches = shared & (minus ^ (minus >> lag))
            correlations[lag] += shared.bit_count() - 2 * mismatches.bit_count()
    if disjoint and occupied.bit_count() != length:
        raise ValueError("the ternary words omit a position")
    if any(correlations):
        raise ValueError("aperiodic complementarity fails")


@dataclass(frozen=True)
class ComplementaryKernel:
    """Transmit each tap as a single (input channel, sign), with the first bit least significant."""

    source_count: int
    schedule: tuple[tuple[int, int], ...]

    @classmethod
    def from_polynomials(cls, words):
        """Position consecutive words at positive odd exponents and use reflections at negative ones."""
        words = tuple(tuple(word) for word in words)
        check_complementary(words, equal_lengths=False)
        schedule = tuple((i, coefficient) for i, word in enumerate(words) for coefficient in word)
        return cls(len(words), schedule)

    @property
    def channels(self):
        return 1 << self.source_count

    @property
    def length(self):
        return 2 * len(self.schedule)

    def tap(self, row, time):
        """Return the unique nonzero signed entry of this output row at the chosen time."""
        if not 0 <= row < self.channels or not 0 <= time < self.length:
            raise ValueError("kernel row or time index is out of range")
        half = len(self.schedule)
        negative_time = time < half
        position = half-1-time if negative_time else time-half
        i, sign = self.schedule[position]
        # Walsh sums on {x, ~x} use the representative with top bit zero.
        complement_mask = self.channels-1
        difference_row = row >= self.channels//2
        representative = row ^ complement_mask if difference_row else row
        flip = bool((representative >> i) & 1) != negative_time
        source = representative ^ complement_mask if flip else representative
        if difference_row and flip:
            sign = -sign
        # Each Z factor strictly before i changes the sign on bit one.
        if (source & ((1 << i)-1)).bit_count() % 2:
            sign = -sign
        return source ^ (1 << i), sign

    def apply(self, words):
        """Concatenate signed input words of length L, giving K(z^L) words(z)."""
        if len(words) != self.channels:
            raise ValueError(f"the kernel needs {self.channels} input words")
        check_complementary(words)
        result = []
        for row in range(self.channels):
            taps = [self.tap(row, t) for t in range(self.length)]
            result.append(tuple(sign * x for col, sign in taps for x in words[col]))
        return tuple(result)

    def verify(self):
        """Compute every coefficient of K* K, retaining nonnegative lags by transposition."""
        rows = [[self.tap(row, t) for t in range(self.length)] for row in range(self.channels)]
        for lag in range(self.length):
            gram = Counter()
            for taps in rows:
                for t in range(self.length-lag):
                    col, left = taps[t]
                    other, right = taps[t+lag]
                    gram[col, other] += left * right
            expected = {(i, i): self.length for i in range(self.channels)} if lag == 0 else {}
            if {key: v for key, v in gram.items() if v} != expected:
                raise ValueError(f"kernel Gram identity fails at lag {lag}")
