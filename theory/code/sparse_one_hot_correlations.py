"""Build and audit sparse cyclic correlations with exact sums at odd length."""

from argparse import ArgumentParser
from math import gcd, isqrt
from random import Random

from theory.code.cyclic_lag_switches import coordinate_sums, four_sums


def dimensions(m):
    if m < 1 or m % 2 == 0:
        raise ValueError("expected a positive odd length")
    b = 1 << isqrt(16 * m - 1).bit_length()
    copies = 2 * ((m - 3 * b - 10) // (2 * b))
    if copies < 2:
        raise ValueError("length too small for the stated allocation")
    return b, copies, m - b * copies


def golay_block_and_correction(b):
    if b < 4 or b & (b - 1):
        raise ValueError("the Golay block length must be dyadic and at least four")
    first, second = [1], [1]
    while 2 * len(first) < b:
        first, second = first + second, first + [-s for s in second]
    block = [(i % 2, (first, second)[i % 2][i // 2]) for i in range(b)]
    mate = [(1 - axis, sign if axis == 0 else -sign)
            for axis, sign in reversed(block)]
    correction = []
    for i, (axis, sign) in enumerate(mate):
        shifted = mate[(i - 2) % b][1] * (-1 if i < 2 else 1)
        correction.append((axis, sign) if shifted != sign else None)
    return block, correction


def order_totals(roots):
    odds = [r for r in roots if r % 2]
    evens = [r for r in roots if r % 2 == 0]
    if len(odds) == 1:
        return evens[0], evens[1], odds[0], evens[2]
    return odds[0], odds[1], odds[2], evens[0]


def build(m, roots=None):
    b, copies, width = dimensions(m)
    if roots is None:
        roots = four_sums(m)
    if len(roots) != 4 or sum(x * x for x in roots) != m:
        raise ValueError("the four squared coordinate sums must add up to the length")
    target = order_totals(roots)
    block, correction = golay_block_and_correction(b)
    tail = [None] * (width - 2 * b)
    if m % 4 == 3:
        tail[:b] = correction

    totals = list(coordinate_sums([v for v in tail if v is not None]))
    duplicate = [None] * b
    for parity in range(2):
        holes = [i for i in range(parity, len(tail), 2) if tail[i] is None]
        other = parity + 2
        residue = (target[parity] + target[other] - totals[parity] - b) % 4
        hole_sum = residue if residue <= 2 else -1
        if abs(hole_sum) > len(holes) or (len(holes) - hole_sum) % 2:
            raise ArithmeticError("the parity holes cannot realize the required sum")
        num_positive = (len(holes) + hole_sum) // 2
        for j, i in enumerate(holes):
            tail[i] = (other, 1 if j < num_positive else -1)
        totals[other] = hole_sum

        entries = []
        for axis in (parity, other):
            difference = target[axis] - totals[axis]
            if difference % 2:
                raise ArithmeticError("the duplicated block requires an even difference")
            value = difference // 2
            entries.extend([(axis, 1 if value >= 0 else -1)] * abs(value))
        left = b // 2 - len(entries)
        if left < 0 or left % 2:
            raise ArithmeticError("the duplicated block has insufficient capacity")
        entries.extend([(parity, 1), (parity, -1)] * (left // 2))
        duplicate[parity::2] = entries

    opposite = [(axis, -sign) for axis, sign in block]
    word = (block + opposite) * (copies // 2)
    return word + duplicate + duplicate + tail, target


def possible_lags(m):
    b, copies, width = dimensions(m)
    positive = set(range(1, width))
    positive.update(j * b for j in range(1, copies))
    return positive | {m - s for s in positive}


def choose_unit(m, lags):
    return avoiding_unit(m, lags, possible_lags(m))


def avoiding_unit(m, lags, allowed_errors):
    normalized = {t % m for t in lags}
    if 0 in normalized:
        raise ValueError("a prescribed lag must be nonzero modulo the length")
    for unit in range(1, m):
        if gcd(unit, m) == 1 and all(unit * t % m not in allowed_errors for t in normalized):
            return unit
    raise ValueError("no unit moves every prescribed lag away from the candidate support")


def cyclic_correlations(word):
    """Compute from the signed sites using exact bit counts, without the support formula."""
    m = len(word)
    masks = [0] * 4
    negative = 0
    for i, (axis, sign) in enumerate(word):
        if axis not in range(4) or sign not in (-1, 1):
            raise ValueError("invalid one-hot entry")
        masks[axis] |= 1 << i
        if sign < 0:
            negative |= 1 << i
    doubled = [bits | (bits << m) for bits in masks]
    double_negative = negative | (negative << m)
    result = [m] + [0] * (m - 1)
    for lag in range(1, m // 2 + 1):
        matches = 0
        for mask, periodic in zip(masks, doubled):
            matches |= mask & (periodic >> lag)
        discordant = matches & (negative ^ (double_negative >> lag))
        result[lag] = result[m - lag] = matches.bit_count() - 2 * discordant.bit_count()
    return result


def replay(m, lags):
    word, target = build(m)
    unit = choose_unit(m, lags)
    permuted = [word[unit * j % m] for j in range(m)]
    observed = cyclic_correlations(permuted)
    support = {t for t in range(1, m) if observed[t]}
    allowed_errors = possible_lags(m)
    if any(t * unit % m not in allowed_errors for t in support):
        raise ArithmeticError("found a correlation outside the predicted support")
    if any(observed[t % m] for t in lags) or coordinate_sums(permuted) != target:
        raise ArithmeticError("prescribed zero or signed sum failed")
    reflection = -pow(unit, -1, m)
    grouped = {i for i, (axis, _) in enumerate(permuted) if axis in (0, 2)}
    if {(reflection - j) % m for j in grouped} != grouped:
        raise ArithmeticError("grouped support is not reflection-invariant")
    return target, unit, len(support), max(abs(x) for x in observed[1:])


def flat_build(m, roots=None, b=None, seed=0):
    """Return the signed word, bulk parameters and outer signs with the specified sum."""
    if m <= 0 or m % 2 == 0:
        raise ValueError("expected a positive odd length")
    if b is None:
        b = 1
        while (4 * b)**3 <= m:
            b *= 4
    side = isqrt(b)
    if b < 4 or side * side != b or b & (b - 1):
        raise ValueError("the block length must be a power of four at least four")
    roots = four_sums(m) if roots is None else tuple(roots)
    if len(roots) != 4 or sum(z*z for z in roots) != m:
        raise ValueError("the four squared coordinate sums must add up to the length")
    g, _ = golay_block_and_correction(b)
    orientation = coordinate_sums(g)[:2]
    main_axis = next(i for i, s in enumerate(orientation) if abs(s) == side)
    main_sign = 1 if orientation[main_axis] > 0 else -1
    g = [(axis ^ main_axis, sign * main_sign) for axis, sign in g]
    mate = [(1-axis, sign if axis == 0 else -sign) for axis, sign in reversed(g)]
    d = b + 1
    goal0, goal1, goal2, goal3 = roots
    a = (side * goal0 + goal2 + d // 2) // d
    r = goal0 - side * a
    remainder = side * goal0 + goal2 - d * a
    mate_count, ones = divmod(abs(goal1), side)
    tail_blocks = abs(remainder) + abs(r) + mate_count + ones
    spare = isqrt(m - 1) + 1
    j = (m - d * tail_blocks - spare) // d
    j -= (j - a) % 2
    if j < max(abs(a), 2):
        raise ValueError("length too small for the requested block and signed sums")

    outer = [1] * ((j + a) // 2) + [-1] * ((j - a) // 2)
    Random(seed).shuffle(outer)
    bulk = g + [(2, 1)]
    word = [(axis, s * coefficient) for coefficient in outer for axis, s in bulk]
    for _ in range(abs(remainder)):
        word.extend([None] * b + [(2, 1 if remainder > 0 else -1)])
    for axis, amount in ((0, r), (1, ones if goal1 >= 0 else -ones)):
        sign = 1 if amount >= 0 else -1
        handle = [(axis, sign)] + [(2, -sign * s) if color == axis else None
                                  for color, s in reversed(g)]
        word.extend(handle * abs(amount))
    mate_sign = 1 if goal1 >= 0 else -1
    word.extend(([(axis, mate_sign * s) for axis, s in mate] + [None]) * mate_count)
    word.extend([None] * (m - len(word)))
    holes = [i for i, unit in enumerate(word) if unit is None]
    if abs(goal3) > len(holes) or (len(holes) - goal3) % 2:
        raise ArithmeticError("axis-3 holes cannot realize the final sum")
    num_positive = (len(holes) + goal3) // 2
    for i, position in enumerate(holes):
        word[position] = (3, 1 if i < num_positive else -1)
    return word, b, outer, remainder


def flat_support(m, b, j):
    d = b + 1
    positive = set(range(1, m - d*j))
    positive.update(range(d, m, d))
    return positive | {m - s for s in positive}


def flat_replay(m, lags, seed):
    word, b, outer, remainder = flat_build(m, seed=seed)
    target = four_sums(m)
    support = flat_support(m, b, len(outer))
    unit = avoiding_unit(m, lags, support)
    permuted = [word[unit * j % m] for j in range(m)]
    observed = cyclic_correlations(permuted)
    if coordinate_sums(permuted) != target or any(observed[t % m] for t in lags):
        raise ArithmeticError("prescribed sum or zero failed")
    if any(observed[t] and unit * t % m not in support for t in range(1, m)):
        raise ArithmeticError("found an error outside the flat-word support")
    outer_peak = max(abs(sum(x*y for x, y in zip(outer, outer[l:])))
                     for l in range(1, len(outer)))
    peak = max(abs(x) for x in observed[1:])
    bound = 2*(b+1)*outer_peak + (m - (b+1)*len(outer)) + 2*abs(remainder)
    if peak > bound:
        raise ArithmeticError("bulk and tail magnitude bound failed")
    return target, unit, sum(bool(x) for x in observed[1:]), peak


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int)
    parser.add_argument("lags", type=int, nargs="*")
    parser.add_argument("--flat", action="store_true", help="use the bulk with a singleton")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    if args.flat:
        target, unit, count, peak = flat_replay(args.m, args.lags, args.seed)
    else:
        target, unit, count, peak = replay(args.m, args.lags)
    print(f"length {args.m}, signed sums {target}, unit {unit}")
    print(f"{count} nonzero displacements have nonzero correlation; maximum magnitude {peak}")
