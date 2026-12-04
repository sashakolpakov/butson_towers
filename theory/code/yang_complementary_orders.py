"""Exact Yang sequence multipliers and symmetric Hadamard orders with prescribed odd part."""

import argparse
import json
from dataclasses import asdict, dataclass
from math import isqrt, prod

from theory.code import symmetric_hadamard_orders as symmetric
from theory.code.clifford_complementary_kernel import check_complementary


def yang_t_sequences(quadruple, golay):
    """Implement Đoković, arXiv:1002.4008, (4.2), with F,G a Golay pair and H=0.

    The printed block contains two signs in its upper or lower row pair at each
    position. Take half their sum and difference to get the disjoint T alphabet.
    """
    if len(quadruple) != 4 or len(golay) != 2:
        raise ValueError("expected a complementary quadruple and a Golay pair")
    check_complementary(quadruple)
    check_complementary(golay)
    a, b, c, d = quadruple
    f, g = golay
    out = ([], [], [], [])

    def append(upper, left, right, left_sign, right_sign):
        offset = 0 if upper else 2
        for x, y in zip(left, right, strict=True):
            x, y = left_sign * x, right_sign * y
            cells = [0, 0, 0, 0]
            cells[offset] = (x + y) // 2
            cells[offset + 1] = (x - y) // 2
            for word, entry in zip(out, cells):
                word.append(entry)

    for k in range(len(f)):
        append(True, a, b, f[-1-k], f[-1-k])
        append(True, c, d, g[k], g[-1-k])
        append(False, a, b, g[-1-k], g[k])
        append(False, c, d, -f[k], -f[k])
    append(True, reversed(b), reversed(a), -1, 1)
    append(False, reversed(d), reversed(c), -1, 1)
    return tuple(tuple(word) for word in out)


def to_binary(disjoint):
    """Apply the order-four Walsh matrix in (2.1) to a disjoint T quadruple."""
    if len(disjoint) != 4:
        raise ValueError("expected four disjoint T sequences")
    check_complementary(disjoint, disjoint=True)
    rows = zip(*disjoint, strict=True)
    return tuple(zip(*((a+b+c+d, a+b-c-d, a-b+c-d, a-b-c+d) for a, b, c, d in rows)))


@dataclass(frozen=True)
class LengthRecipe:
    twos: int
    tens: int
    yang_factors: tuple[int, ...]

    @property
    def length(self):
        return (2**self.twos * 10**self.tens
                * prod(4*g + 2 for g in self.yang_factors))

    def binary_quadruple(self):
        pair = symmetric.golay_pair(2**self.twos * 10**self.tens)
        quadruple = (*pair, *pair)
        for g in self.yang_factors:
            quadruple = to_binary(yang_t_sequences(quadruple, symmetric.golay_pair(g)))
        return quadruple


def approximate_length(bound):
    """Round down by replacing unspent smooth factors 4g with 4g+2, using integers only."""
    if bound < 1:
        raise ValueError("the length bound must be positive")
    tens = 0
    ten_power = 1
    root = isqrt(bound)
    while 10 * ten_power <= root:
        ten_power *= 10
        tens += 1
    twos = (bound // ten_power).bit_length() - 1
    current = ten_power << twos
    chosen = []
    while current < bound and twos >= 2:
        # The update is current + current/(2g), so g >= ceil(current/(2*gap)).
        gap = bound - current
        threshold = (current + 2*gap - 1) // (2*gap)
        best = None
        power = 1
        for b in range(tens + 1):
            a = ((threshold - 1) // power).bit_length()
            if a <= twos - 2:
                candidate = (power << a, a, b)
                if best is None or candidate < best:
                    best = candidate
            power *= 10
        if best is None:
            break
        g, a, b = best
        current += current // (2*g)
        twos -= a + 2
        tens -= b
        chosen.append(g)
    result = LengthRecipe(twos, tens, tuple(chosen))
    if result.length != current or current > bound:
        raise ArithmeticError("inconsistent Yang factorization")
    return result


def decompose(total):
    if total < 0:
        raise ValueError("the length sum must be nonnegative")
    terms = []
    while total:
        recipe = approximate_length(total)
        terms.append(recipe)
        total -= recipe.length
    return tuple(terms)


def cyclic_channels(families, singleton=0):
    """Pack each even jointly complementary family into pairs, adding singleton Golay pairs."""
    if not isinstance(singleton, int) or singleton < 0:
        raise ValueError("the number of singleton pairs must be a nonnegative integer")
    pairs = []
    for family in families:
        if not len(family) or len(family) % 2:
            raise ValueError("expected an even number of binary sequences")
        check_complementary(family)
        pairs.extend(zip(family[::2], family[1::2]))
    pairs.extend([((1,), (1,))] * singleton)
    q = 1 + 2 * sum(len(a) for a, _ in pairs)
    channels = [[0] * (2*q), [0] * (2*q)]
    channels[0][0] = channels[1][q] = 1
    start = 1
    for a, b in pairs:
        channels.extend(symmetric.reflected_pair_channels(a, b, q, start))
        start += len(a)
    return channels


def symmetric_from_families(q, families, singleton_pairs, exponent=None):
    """Build the indexed symmetric order from the jointly complementary families."""
    families = tuple(families)
    channels = cyclic_channels(families, singleton_pairs)
    if len(channels[0]) != 2*q:
        raise ValueError("the intervals do not give the prescribed odd part")
    if q == 1:
        return symmetric.construct(q, exponent)
    family_lengths = tuple(len(family[0]) for family in families)
    words = tuple(symmetric.blocks(channels))
    base_exponent = 1 + 4 * len(words[0][1])
    if exponent is None:
        exponent = base_exponent
    if exponent < base_exponent:
        raise ValueError(f"the selected recipe needs exponent at least {base_exponent}")
    symmetric.check_seeds()
    return symmetric.SymmetricOrder(q, family_lengths, words, base_exponent, exponent)


def construct(q, exponent=None):
    if q < 1 or q % 2 == 0:
        raise ValueError("the odd part q must be positive and odd")
    width, singleton = divmod((q - 1)//2, 2)
    recipes = decompose(width)
    families = (r.binary_quadruple() for r in recipes)
    return symmetric_from_families(q, families, singleton, exponent)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--length-bound", type=int, help="factor one attainable length below a bound")
    target.add_argument("--q", type=int, help="odd part of an indexed symmetric Hadamard matrix")
    parser.add_argument("--exponent", type=int, help="target power of two multiplying q")
    parser.add_argument("--verify", action="store_true", help="check every cyclic Gram block")
    parser.add_argument("--entry", type=int, nargs=2, action="append", metavar=("ROW", "COL"))
    args = parser.parse_args()
    try:
        if args.length_bound is not None:
            if args.verify or args.entry or args.exponent is not None:
                parser.error("matrix options require --q")
            recipe = approximate_length(args.length_bound)
            result = {"bound": args.length_bound, "length": recipe.length, **asdict(recipe)}
        else:
            h = construct(args.q, args.exponent)
            if args.verify:
                h.verify()
            result = {"q": h.q, "lengths": h.lengths, "base_exponent": h.base_exponent,
                      "exponent": h.exponent, "order": h.order, "all_cyclic_gram_blocks_checked": args.verify,
                      "entries": [{"row": i, "col": j, "value": h.entry(i, j)} for i, j in args.entry or ()]}
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
