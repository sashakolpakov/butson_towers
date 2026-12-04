"""Four disjoint cyclic words at length 2h+1, with h odd.

The coordinate sums have squared norm 2h+1, and every nonzero
scalar periodic autocorrelation is divisible by four.
"""

from argparse import ArgumentParser
from math import gcd, isqrt
from random import Random


def reflection_bits(h, length):
    """Axis bits and reflected sign differences from an interval inverse in F_2."""
    center = h // 2
    radius = length // 2
    all_bits = (1 << h) - 1
    axis = ((1 << length) - 1) << (center - radius)
    steps = pow(length, -1, h)
    inverse = sum(1 << ((center + radius + j * length) % h) for j in range(steps))
    if steps % 2 == 0:
        inverse ^= all_bits

    # In ordinary polynomial coordinates Q = (z^(h-1) + D*T)/J.
    remainder = 1 << (h - 1)
    for j in range(center - radius, center + radius + 1):
        remainder ^= inverse << j
    quotient = 0
    while remainder.bit_length() >= h:
        shift = remainder.bit_length() - h
        quotient |= 1 << shift
        remainder ^= all_bits << shift
    if remainder:
        raise ArithmeticError("Interval inverse failed exact polynomial division")
    paired = axis ^ inverse
    scalar = all_bits ^ axis ^ (paired & ~axis) ^ quotient
    return axis, scalar, paired


def pair_choices(target, pairs, has_center):
    """Return the center sign and number of positive aligned pairs if feasible."""
    for middle in ((1, -1) if has_center else (0,)):
        remainder = target - middle + 2 * pairs
        if remainder % 4 == 0 and 0 <= remainder <= 4 * pairs:
            return middle, remainder // 4
    return None


def three_sums(h, aligned):
    """Match a three-square representation to the available sign pairs."""
    n = 2 * h
    for even in range(0, min(isqrt(n), 2 * aligned[1]) + 1, 2):
        even_choice = pair_choices(even, aligned[1], False)
        if even_choice is None:
            continue
        residual = n - even * even
        for odd in range(1, min(isqrt(residual), 2 * aligned[0] + 1) + 1, 2):
            other = isqrt(residual - odd * odd)
            if odd * odd + other * other != residual:
                continue
            first = pair_choices(odd, aligned[0], True)
            third = pair_choices(other, aligned[2], True)
            if first is not None and third is not None:
                return first, even_choice, third
    return None


def build(h, seed=0):
    """Return a list of (axis, sign) pairs, guaranteed for all large odd h."""
    if h < 3 or h % 2 == 0:
        raise ValueError("h must be odd and at least three")
    center = h // 2
    rng = Random(seed)
    lengths = [length for length in range(1, h, 2) if gcd(length, h) == 1]

    def priority(length):
        inverse = pow(length, -1, h)
        in_range = h <= 4 * length and 2 * length <= h and h <= 64 * inverse <= 63 * h
        return (not in_range, abs(3 * length - h))

    lengths.sort(key=priority)
    for length in lengths:
        axis, scalar, paired = reflection_bits(h, length)
        categories = ([0] * h, [1 + ((axis >> j) & 1) for j in range(h)])
        aligned = [0, 0, 0]
        for labels, bits in zip(categories, (scalar, paired)):
            for j in range(center):
                if not ((bits >> j) & 1):
                    aligned[labels[j]] += 1
        choices = three_sums(h, aligned)
        if choices is None:
            continue

        pair_signs = []
        for count, (_, positive) in zip(aligned, choices):
            orientations = [1] * positive + [-1] * (count - positive)
            rng.shuffle(orientations)
            pair_signs.append(orientations)
        word = [(3, 1)]
        blocks = []
        for labels, bits in zip(categories, (scalar, paired)):
            signs = [1] * h
            signs[center] = choices[labels[center]][0]
            for j in range(center):
                color = labels[j]
                if (bits >> j) & 1:
                    signs[j] = rng.choice((-1, 1))
                    signs[h - 1 - j] = -signs[j]
                else:
                    sign = pair_signs[color].pop()
                    signs[j] = signs[h - 1 - j] = sign
            blocks.append(signs)
        # Outside the central interval, exactly one pair is aligned.
        # Its two signs determine the opposed pair in the other block.
        left, right = blocks
        for j in range((h - length) // 2):
            mirror = h - 1 - j
            if left[j] == left[mirror]:
                right[j], right[mirror] = left[j], -left[j]
            else:
                left[j], left[mirror] = right[j], -right[j]
        for labels, signs in zip(categories, blocks):
            word.extend(zip(labels, signs))
        return word
    raise ValueError("No suitable interval and signs at this length")


def audit(word):
    """Recompute the total sums and every distinct cyclic lag directly."""
    m = len(word)
    totals = [0] * 4
    for axis, sign in word:
        if axis not in range(4) or sign not in (-1, 1):
            raise ValueError("Expected signed coordinate units")
        totals[axis] += sign
    correlations = []
    for lag in range(1, m // 2 + 1):
        shifted = word[lag:] + word[:lag]
        correlations.append(sum(s * v for (i, s), (j, v) in zip(word, shifted) if i == j))
    if sum(v * v for v in totals) != m or any(r % 4 for r in correlations):
        raise ArithmeticError("Total norm or a lag congruence failed")
    return totals, correlations


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("h", type=int, help="odd half-length of a cycle of size 2h+1")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    word = build(args.h, args.seed)
    totals, correlations = audit(word)
    print(f"length {len(word)}, coordinate sums {totals}, squared norm {sum(v*v for v in totals)}")
    print(f"all lags divisible by four; {sum(r != 0 for r in correlations)} of "
          f"{len(correlations)} distinct nonzero lags have nonzero correlation; "
          f"largest absolute correlation {max(map(abs, correlations))}")
