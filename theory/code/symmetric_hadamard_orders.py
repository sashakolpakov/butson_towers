"""Exact, factorized replay of the symmetric Hadamard construction from Golay pairs."""

import argparse
import json
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import product

import numpy as np


@lru_cache(maxsize=1)
def seeds():
    """Index each order-16 sign matrix by the four bits, least significant first."""
    x = np.array([[(i >> k) & 1 for k in range(4)] for i in range(16)], dtype=int)
    bilinear_forms = (
        ("1000", "0100", "0010", "0001"),
        ("0011", "0111", "1100", "1101"),
        ("1011", "0111", "1110", "1101"),
    )
    a, b, c, d = x.T
    forms = (np.zeros(16, dtype=int), b + a*b + b*d + c*d, a*b + a*c + b*d + c*d)
    result = {}
    for label, lines, quadratic in zip("EFG", bilinear_forms, forms):
        m = np.array([[int(bit) for bit in line] for line in lines])
        parity = (quadratic[:, None] + x @ m @ x.T + quadratic[None, :]) % 2
        result[label] = 1 - 2 * parity
        result[label].setflags(write=False)
    return result


def check_seeds():
    e, f, g = seeds().values()
    for h in (e, f, g):
        if not (np.array_equal(h, h.T) and np.array_equal(h @ h, 16 * np.eye(16, dtype=int))):
            raise ValueError("invalid symmetric Hadamard seed")
    for a, b, sign in ((e, f, 1), (e, g, 1), (f, g, -1)):
        if not np.array_equal(a @ b, sign * (b @ a)):
            raise ValueError("seed commutation identity failed")


def reflected_pair_channels(a, b, q, start):
    """Place a on its interval, b on its reflection, then form the two channels."""
    plus = [0] * (2*q)
    minus = [0] * (2*q)
    for u, (x, y) in enumerate(zip(a, b, strict=True), start):
        plus[u], plus[-u] = x, y
        minus[q+u], minus[q-u] = x, -y
    return plus, minus


def golay_circulants(pairs):
    """Tile Z/(2q) by the two singletons and two channels per Golay pair."""
    pairs = tuple(pairs)
    width = sum(len(a) for a, _ in pairs)
    q = 2 * width + 1
    n = 2 * q
    first = [0] * n
    middle = [0] * n
    first[0] = middle[q] = 1
    channels = [first, middle]
    start = 1
    for a, b in pairs:
        length = len(a)
        if not length or len(b) != length or any(v not in (-1, 1) for seq in (a, b) for v in seq):
            raise ValueError("each input must be a pair of sign sequences of equal positive length")
        for lag in range(1, length):
            if sum(s[i] * s[i + lag] for s in (a, b) for i in range(length - lag)):
                raise ValueError("input pair is not Golay complementary")
        channels.extend(reflected_pair_channels(a, b, q, start))
        start += length
    return channels


def anticommuting_words(count):
    """Represent count anticommuting symmetric signs in max(count-1,0) slots."""
    if count == 0:
        return []
    slots = count - 1
    return ["G" * i + "F" + "E" * (slots - i - 1) for i in range(slots)] + ["G" * slots]


def _odd_clique_words(even_count, odd_count):
    """Restrict the odd cover in Buchanan et al., arXiv:2408.08598, Theorem 12."""
    even_pairs = even_count // 2
    pair_count = even_pairs + odd_count // 2
    words = []
    for count, start, stop in ((even_count, 0, even_pairs),
                               (odd_count, even_pairs, pair_count)):
        # Each family has a distinguished vertex and two vertices per pair.
        distinguished = "".join("G" if start <= j < stop else "E" for j in range(pair_count))
        family = [distinguished + "E"]
        for pair in range(start, stop):
            for endpoint in (0, 1):
                letters = ["E"] * pair_count
                for j in range(pair_count):
                    if endpoint == int(start <= j < pair):
                        letters[j] = "G"
                letters[pair] = "F"
                family.append("".join(letters) + "FG"[endpoint])
        words.extend(family[:count])
    return words


def _channel_words(even_count, odd_count, compact):
    even_slots = max(0, even_count - 1)
    odd_slots = max(0, odd_count - 1)
    odd_cover_slots = even_count // 2 + odd_count // 2 + 1
    if compact and odd_cover_slots < even_slots + odd_slots:
        return _odd_clique_words(even_count, odd_count)
    return ([w + "E" * odd_slots for w in anticommuting_words(even_count)]
            + ["E" * even_slots + w for w in anticommuting_words(odd_count)])


def blocks(channels, *, compact=False):
    """Return the signed tensor word at each cyclic index of the symmetric array."""
    if not channels or not channels[0]:
        raise ValueError("expected a nonempty list of nonempty cyclic channels")
    n = len(channels[0])
    even = []
    odd = []
    for row in channels:
        if len(row) != n or any(x not in (-1, 0, 1) for x in row):
            raise ValueError("invalid signed cyclic sequence")
        if any(bool(x) != bool(row[-j]) for j, x in enumerate(row)):
            raise ValueError("support must be invariant under reflection")
        sym = [(x + row[-j]) // 2 for j, x in enumerate(row)]
        skew = [(x - row[-j]) // 2 for j, x in enumerate(row)]
        if any(sym):
            even.append(sym)
        if any(skew):
            odd.append(skew)

    words = _channel_words(len(even), len(odd), compact)
    result = []
    for j in range(n):
        occupied = [(s[j], w) for s, w in zip(even + odd, words) if s[j]]
        if len(occupied) != 1:
            raise ValueError("the supports must partition the cyclic indices")
        result.append(occupied[0])
    return result


def check_gram(entries):
    """Check every cyclic Gram block, reducing only by the verified seed products."""
    if not entries:
        raise ValueError("expected at least one cyclic entry")
    check_seeds()
    n = len(entries)
    slots = len(entries[0][1])
    d = 16**slots
    if any(sign not in (-1, 1) or len(word) != slots or set(word) - set("EFG")
           for sign, word in entries):
        raise ValueError("invalid signed coefficient word")
    # Equal letters contribute 16I. Other products appear in E,F,G order.
    local = {}
    for a, b in product("EFG", repeat=2):
        word = "I" if a == b else "".join(sorted((a, b)))
        factor = -1 if (a, b) == ("G", "F") else 1
        if a == b:
            factor = 16
        local[a, b] = word, factor
    for lag in range(n):
        sums = Counter()
        for u, (s, left) in enumerate(entries):
            t, right = entries[(u + lag) % n]
            weight = s * t
            word = []
            for a, b in zip(left, right):
                item, factor = local[a, b]
                word.append(item)
                weight *= factor
            sums[tuple(word)] += weight
        actual = {w: v for w, v in sums.items() if v}
        expected = {("I",) * slots: n * d} if lag == 0 else {}
        if actual != expected:
            raise ValueError(f"Gram identity fails at lag {lag}")
    return n * d


GOLAY_TWO = ((1, 1), (1, -1))
GOLAY_TEN = ((1, 1, -1, 1, -1, 1, -1, -1, 1, 1),
             (1, 1, -1, 1, 1, 1, 1, 1, -1, -1))


def greedy_lengths(total):
    """Subtract the largest 2^a 10^b not exceeding the remainder."""
    if total < 0:
        raise ValueError("the length sum must be nonnegative")
    choices = []
    tens = 1
    while tens <= total:
        value = tens
        while value <= total:
            choices.append(value)
            value *= 2
        tens *= 10
    choices.sort()
    result = []
    while total:
        value = choices[bisect_right(choices, total) - 1]
        result.append(value)
        total -= value
    return tuple(result)


def turyn_product(left, right):
    """Compose two Golay pairs with the first sequence index varying fastest."""
    a, b = left
    c, d = right
    plus = [(x + y) // 2 for x, y in zip(a, b, strict=True)]
    minus = [(x - y) // 2 for x, y in zip(a, b, strict=True)]
    first, second = [], []
    for j, (x, y) in enumerate(zip(c, d, strict=True)):
        for p, m in zip(plus, minus):
            first.append(p * x + m * y)
            second.append(p * d[-1-j] - m * c[-1-j])
    return tuple(first), tuple(second)


def golay_pair(length):
    if length < 1:
        raise ValueError("the length must be a positive product of 2 and 10")
    pair = ((1,), (1,))
    for base, seed in ((10, GOLAY_TEN), (2, GOLAY_TWO)):
        while length % base == 0:
            pair = turyn_product(pair, seed)
            length //= base
    if length != 1:
        raise ValueError("the length must be a positive product of 2 and 10")
    return pair


@dataclass(frozen=True)
class SymmetricOrder:
    q: int
    lengths: tuple
    words: tuple
    base_exponent: int
    exponent: int

    @property
    def order(self):
        return self.q << self.exponent

    def entry(self, row, col):
        """Evaluate Walsh-padding, cyclic Hankel, and order-16 tensor factors."""
        if not (0 <= row < self.order and 0 <= col < self.order):
            raise ValueError("row and column must be zero-based indices below the order")
        base = self.q << self.base_exponent
        walsh_row, row = divmod(row, base)
        walsh_col, col = divmod(col, base)
        block_size = base // len(self.words)
        i, row = divmod(row, block_size)
        j, col = divmod(col, block_size)
        sign, word = self.words[(i + j) % len(self.words)]
        if (walsh_row & walsh_col).bit_count() % 2:
            sign = -sign
        factors = seeds()
        for letter in reversed(word):
            sign *= int(factors[letter][row & 15, col & 15])
            row >>= 4
            col >>= 4
        return sign

    def verify(self):
        """Replay the unpadded Gram directly from the actual cyclic tensor words."""
        if check_gram(self.words) != self.q << self.base_exponent or self.exponent < self.base_exponent:
            raise ValueError("order metadata is inconsistent with the verified tensor words")


def construct(q, exponent=None, *, compact=False):
    """Construct the greedy symmetric order and retain an indexed entry recipe."""
    if q < 1 or q % 2 == 0:
        raise ValueError("q must be a positive odd integer")
    lengths = greedy_lengths((q - 1) // 2)
    if q == 1:
        words = ((1, ""),)
        base_exponent = 0
    else:
        pairs = (golay_pair(length) for length in lengths)
        words = tuple(blocks(golay_circulants(pairs), compact=compact))
        base_exponent = 1 + 4 * len(words[0][1])
    if exponent is None:
        exponent = base_exponent
    if exponent < base_exponent:
        raise ValueError(f"this recipe needs exponent at least {base_exponent}")
    check_seeds()
    return SymmetricOrder(q, lengths, words, base_exponent, exponent)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=int, help="positive odd part, at most 511 for the CLI replay")
    parser.add_argument("--exponent", type=int, help="target 2-adic exponent (default: unpadded recipe)")
    parser.add_argument("--entry", nargs=2, type=int, action="append", metavar=("ROW", "COL"),
                        help="return a zero-based indexed entry; can be repeated")
    parser.add_argument("--verify", action="store_true", help="check every unpadded cyclic Gram block")
    parser.add_argument("--compact", action="store_true",
                        help="use shorter tensor words when they reduce the base exponent")
    args = parser.parse_args()
    if args.q is None:
        if args.exponent is not None or args.entry or args.verify:
            parser.error("supply --q for an indexed or verified construction")
        for q in (3, 5):
            matrix = construct(q, compact=args.compact)
            matrix.verify()
            print(f"Golay length {matrix.lengths[0]}, symmetric Hadamard order {matrix.order}")
        return
    if not 1 <= args.q <= 511 or (args.exponent is not None and not 0 <= args.exponent <= 4096):
        parser.error("the bounded CLI accepts 1 <= q <= 511 and 0 <= exponent <= 4096")
    try:
        matrix = construct(args.q, args.exponent, compact=args.compact)
        if args.verify:
            matrix.verify()
        entries = [{"row": i, "col": j, "value": matrix.entry(i, j)} for i, j in args.entry or ()]
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps({"q": matrix.q, "golay_lengths": matrix.lengths, "order": matrix.order,
                      "base_exponent": matrix.base_exponent, "exponent": matrix.exponent,
                      "all_cyclic_gram_blocks_checked": args.verify, "entries": entries}, indent=2))


if __name__ == "__main__":
    main()
