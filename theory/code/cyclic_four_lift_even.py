"""Exact replay of the folded four-channel construction for m=2h+1, h even."""

from argparse import ArgumentParser
from math import isqrt
from random import Random

from theory.code.cyclic_four_lift import audit, pair_choices


def long_mask(t):
    """Return the interior axis and reflected sign difference on C_(2t)."""
    h = 2 * t
    if t % 2:
        axis = [int(i != 0 and i % 2 == 0) for i in range(h)]
        return axis, [0] * h

    period = [i % 2 for i in range(t)]
    # At these two finite sizes the empty hole set has too few aligned
    # odd-axis pairs. The hole at 3 and its reflection both have two
    # occupied neighbors at distance two, as in the general construction.
    include_first_hole = t in (6, 12)
    for hole in range(3, t, 6):
        if 4 * hole >= t and not (hole == 3 and include_first_hole):
            break
        period[hole] = period[-hole] = 0
    axis = period * 2
    difference = []
    for i, color in enumerate(axis):
        if color:
            correction = period[(i - 2) % t] ^ period[(i + 2) % t]
        else:
            correction = int(i == 2) ^ int(i == h - 2)
        difference.append(color ^ correction)
    if difference[0] or difference[t]:
        raise ValueError("Folded mask has a nonzero reflection bit at a fixed position")
    return axis, difference


def window_mask(t, radius):
    """Use seven thickened hole centers to clear both ends of the long block."""
    step = t // 15
    if radius < 1 or 2 * radius >= step:
        raise ValueError("Window is too wide for disjoint folded intervals at this length")
    holes = {(c * step + u) % t for c in (-4, -3, -1, 0, 1, 3, 4)
             for u in range(-radius, radius + 1)}
    neighbors = {(c * step + u) % t for c in (-7, -6, -5, -2, 2, 5, 6, 7)
                 for u in range(-radius, radius + 1)}
    h = 2 * t
    exceptional = {(c * step) % h for c in (-3, -1, 1, 3)}
    axis = [int(i % t not in holes) for i in range(h)]
    difference = [color ^ int(i % t in neighbors or i in exceptional)
                  for i, color in enumerate(axis)]
    return axis, difference


def margin_choices(h, aligned, fixed=(1, 1)):
    """Yield feasible long-block signs, trying the smallest short-block sum first."""
    m = 2 * h + 1
    for short in range(0, isqrt(m) + 1, 2):
        remainder = m - short * short
        for first in range(0, isqrt(remainder) + 1, 2):
            odd_square = remainder - first * first
            odd = isqrt(odd_square)
            if odd * odd != odd_square:
                continue
            # Each long-block axis has a positive endpoint; axis zero has the center.
            first_choice = pair_choices(first - fixed[0], aligned[0], True)
            if first_choice is None:
                continue
            for signed_odd in (odd, -odd):
                odd_choice = pair_choices(signed_odd - fixed[1], aligned[1], False)
                if odd_choice is not None:
                    yield short, first_choice[0], (first_choice[1], odd_choice[1])


def short_reflection(long_word):
    """Compute the required mirror bits by exact aperiodic correlation."""
    h = len(long_word) - 1
    masks = [0, 0]
    negative = 0
    for i, (axis, sign) in enumerate(long_word):
        masks[axis - 1] |= 1 << i
        if sign == -1:
            negative |= 1 << i
    reflection = []
    previous = 0
    for lag in range(1, h // 2 + 1):
        matches = (masks[0] & (masks[0] >> lag)) | (masks[1] & (masks[1] >> lag))
        disagreements = matches & (negative ^ (negative >> lag))
        correlation = matches.bit_count() - 2 * disagreements.bit_count()
        twice_prefix = h - lag + correlation
        if twice_prefix % 2:
            raise ArithmeticError("Long-block correlation violates axis parity")
        prefix = (twice_prefix // 2) % 2
        reflection.append(previous ^ prefix)
        previous = prefix
    return reflection


def build_with_window(h, window=None, seed=0):
    """Fix all signed correlations at lags h-window through h to zero."""
    if h < 2 or h % 2:
        raise ValueError("h must be even and at least two")
    t = h // 2
    if window is None:
        window = t // 32
    if not 0 <= window < t:
        raise ValueError("window must be between zero inclusive and h/2 exclusive")
    if window == 0:
        return build(h, seed)
    base_radius = min(t // 32, (t // 15 - 1) // 2)
    radius = max(window, base_radius)
    axis, difference = window_mask(t, radius)
    rng = Random(seed)

    # Read the Rudin--Shapiro prefix by counting adjacent binary 11s.
    # Both boundary stretches share the first axis and have equal mirror signs.
    long_word = [(1, 1)] * (h + 1)
    long_word[h] = (2, 1)
    for i in range(1, t):
        sign = 1
        if i <= window:
            sign = (-1) ** ((i & (i >> 1)).bit_count() % 2)
        mirror = -sign if difference[i] else sign
        long_word[i] = (axis[i] + 1, sign)
        long_word[h - i] = (axis[i] + 1, mirror)
    short_left = [long_word[i][1] for i in range(window)]
    short_right = [-long_word[h - 1 - i][1] for i in range(window)]
    fixed_short = sum(short_left) + sum(short_right)
    if fixed_short != long_word[0][1] - long_word[window][1]:
        raise ArithmeticError("Fixed short boundary sum failed to telescope")

    # Outside those prefixes, flipping one long reflection pair toggles
    # just its own prefix parity. A run of equal parities gives a run
    # of free aligned short pairs, with capacity for its prescribed sum.
    prefixes = [0]
    for bit in short_reflection(long_word):
        prefixes.append(prefixes[-1] ^ bit)
    needed = (isqrt(2 * h + 1) + abs(fixed_short) + 1) // 2
    end = window + needed + 1
    if end >= t:
        raise ValueError("Window leaves too few long pairs to reserve short-block capacity")
    for i in range(window + 1, end + 1):
        if prefixes[i]:
            for pos in (i, h - i):
                color, sign = long_word[pos]
                long_word[pos] = (color, -sign)

    fixed = [1, 1]
    aligned = [0, 0]
    for i in range(1, t):
        if i <= end:
            fixed[axis[i]] += long_word[i][1] + long_word[h - i][1]
        elif not difference[i]:
            aligned[axis[i]] += 1
    for target, center, positive in margin_choices(h, aligned, fixed):
        long_word[t] = (1, center)
        orientations = []
        for available, count in zip(aligned, positive):
            choices = [1] * count + [-1] * (available - count)
            rng.shuffle(choices)
            orientations.append(choices)
        for i in range(end + 1, t):
            color = axis[i]
            if difference[i]:
                sign = rng.choice((-1, 1))
                mirror = -sign
            else:
                sign = mirror = orientations[color].pop()
            long_word[i] = (color + 1, sign)
            long_word[h - i] = (color + 1, mirror)
        reflection = short_reflection(long_word)
        if any(reflection[i] != (short_left[i] != short_right[i]) for i in range(window)):
            raise ArithmeticError("Boundary templates disagree with a required reflection")
        if any(reflection[window + 1:end]):
            raise ArithmeticError("Reserved short-block pairs are not aligned")
        available = reflection[window:].count(0)
        choice = pair_choices(target - fixed_short, available, False)
        if choice is None:
            raise ArithmeticError("Reserved short-block capacity or sum residue failed")
        count = choice[1]
        choices = [1] * count + [-1] * (available - count)
        rng.shuffle(choices)
        short_word = [(0, 1)] * h
        for i, opposed in enumerate(reflection):
            if i < window:
                sign, mirror = short_left[i], short_right[i]
            else:
                sign = rng.choice((-1, 1)) if opposed else choices.pop()
                mirror = -sign if opposed else sign
            short_word[i], short_word[h - 1 - i] = (0, sign), (0, mirror)
        return long_word + short_word
    raise ValueError("No three-square assignment fits the remaining long-block pairs")


def build(h, seed=0, max_attempts=128):
    """Build a signed word; bounded sampling can fail to find enough aligned pairs."""
    if h < 2 or h % 2:
        raise ValueError("h must be an even integer of at least two")
    if max_attempts < 1:
        raise ValueError("max_attempts must be positive")
    t = h // 2
    axis, difference = long_mask(t)
    aligned = [0, 0]
    for i in range(1, t):
        if not difference[i]:
            aligned[axis[i]] += 1
    rng = Random(seed)
    tried = 0
    for target, center, positive in margin_choices(h, aligned):
        for _ in range(max_attempts):
            tried += 1
            long_word = [(1, 1)] * (h + 1)
            long_word[h] = (2, 1)
            long_word[t] = (1, center)
            orientations = []
            for available, count in zip(aligned, positive):
                choices = [1] * count + [-1] * (available - count)
                rng.shuffle(choices)
                orientations.append(choices)
            for i in range(1, t):
                color = axis[i]
                if difference[i]:
                    sign = rng.choice((-1, 1))
                    mirror = -sign
                else:
                    sign = mirror = orientations[color].pop()
                long_word[i] = (color + 1, sign)
                long_word[h - i] = (color + 1, mirror)
            reflection = short_reflection(long_word)
            available = reflection.count(0)
            short_choice = pair_choices(target, available, False)
            if short_choice is None:
                continue
            count = short_choice[1]
            choices = [1] * count + [-1] * (available - count)
            rng.shuffle(choices)
            short_word = [(0, 1)] * h
            for i, opposed in enumerate(reflection):
                sign = rng.choice((-1, 1)) if opposed else choices.pop()
                short_word[i] = (0, sign)
                short_word[h - 1 - i] = (0, -sign if opposed else sign)
            return long_word + short_word
    if not tried:
        raise ValueError("No three-square assignment fits this finite folded mask")
    raise RuntimeError(f"No feasible short-block signing in {tried} sampled long blocks")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("h", type=int, help="even half-length of the cycle of size 2h+1")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--max-attempts", type=int, default=128,
                        help="maximum long-block samples per feasible three-square assignment")
    parser.add_argument("--window", type=int, help="force exact zero at lags h-window through h")
    args = parser.parse_args()
    try:
        if args.window is None:
            word = build(args.h, args.seed, args.max_attempts)
        else:
            word = build_with_window(args.h, args.window, args.seed)
    except (ValueError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")
    sums, correlations = audit(word)
    if args.window is not None and any(correlations[-(args.window + 1):]):
        raise ArithmeticError("Terminal window contains a nonzero correlation")
    print(f"length {len(word)}, coordinate sums {sums}, squared norm {sum(s*s for s in sums)}")
    print(f"all lags divisible by four; {sum(r != 0 for r in correlations)} of "
          f"{len(correlations)} distinct nonzero lags have nonzero correlation; "
          f"largest absolute correlation {max(map(abs, correlations))}")
