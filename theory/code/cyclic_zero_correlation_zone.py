"""Cyclic zero-zone construction with signed coordinate sums and reflected plane support."""

from functools import lru_cache
from math import isqrt
from operator import index

from theory.code.cyclic_lag_switches import coordinate_sums, correlations, four_sums
from theory.code.symmetric_hadamard_orders import golay_pair

P = (1, 2)
Q = (0, 3)


@lru_cache(maxsize=None)
def _block(length):
    first, second = golay_pair(length)
    return tuple((0 if a == b else 1, a) for a, b in zip(first, second, strict=True))


def _neg(word):
    return tuple((axis, -s) for axis, s in word)


def _mate(word):
    return tuple((1 - axis, sign if axis == 0 else -sign)
                 for axis, sign in reversed(word))


def _sum_block(magnitude, axis, sign):
    """Multiply a Golay block by its two-column matrix to obtain sum ±magnitude."""
    g = _block(magnitude)
    columns = (g, _neg(_mate(g)))
    plane = P if axis in P else Q
    other = next(j for j in plane if j != axis)
    return tuple((axis if j == 0 else other, sign * a * b)
                 for column, a in g for j, b in columns[column])


def _greedy(remainder):
    pieces = []
    lengths = []
    power_of_ten = 1
    while power_of_ten <= remainder:
        length = power_of_ten
        while length <= remainder:
            lengths.append(length)
            length *= 2
        power_of_ten *= 10
    for length in sorted(lengths, reverse=True):
        count, remainder = divmod(remainder, length)
        pieces.extend([length] * count)
    return pieces


def _pieces(n, largest, factor=1):
    """Use a common factor in all summands above the chosen residue scale."""
    count, remainder = divmod(n, largest)
    high, low = divmod(remainder, factor)
    return [largest] * count + [factor * q for q in _greedy(high)] + _greedy(low)


def _inflate(word, scale, plane):
    """Left-multiply by the common two-column polynomial, keeping the sum direction."""
    if scale == 1:
        return word
    g = _block(scale)
    columns = {}
    for column in (g, _mate(g)):
        totals = coordinate_sums(column)
        axis = next(j for j in (0, 1) if totals[j])
        if abs(totals[axis]) != isqrt(scale) or totals[1 - axis]:
            raise ArithmeticError("a square dyadic block must have an axial sum")
        sign = 1 if totals[axis] > 0 else -1
        columns[plane[axis]] = [(plane[j], sign * s) for j, s in column]
    return tuple((j, a * b) for axis, a in word for j, b in columns[axis])


def build(m, totals=None, width=None, *, scale=1, rng=None):
    """Return the cyclic signed-axis word and its guaranteed inclusive zone width.

    Both width and scale are powers of four, with scale ≤ width. Without a
    requested width use the greatest power of four this layout admits.
    An optional random.Random instance chooses balanced signs on the large blocks.
    """
    m = index(m)
    roots = tuple(map(index, totals)) if totals is not None else four_sums(m)
    if m < 1 or len(roots) != 4 or sum(r * r for r in roots) != m:
        raise ValueError("need four integral target sums with squared norm equal to the length")
    if (roots[1] + roots[2]) % 2:
        raise ValueError("coordinates 1 and 2 must have the same parity")
    scale = index(scale)
    if scale < 1 or scale & (scale - 1) or isqrt(scale) ** 2 != scale:
        raise ValueError("scale must be a positive power of four")
    if width is None:
        width = 1
        while 24 * 4 * width <= m:
            width *= 4
        while width >= scale:
            blocks = _layout(m, roots, width, scale, rng)
            if blocks is not None:
                break
            width //= 4
        else:
            raise ValueError("the reflected runs have insufficient capacity at this length")
    else:
        width = index(width)
        if width < scale or width & (width - 1) or isqrt(width) ** 2 != width:
            raise ValueError("width must be a power of four at least as large as the scale")
        blocks = _layout(m, roots, width, scale, rng)
    if blocks is None:
        raise ValueError("insufficient interior gaps for the requested width")
    word = [letter for block in blocks for letter in block]
    if len(word) != m or coordinate_sums(word) != roots:
        raise ArithmeticError("length or coordinate sums failed")
    return word, width


def _layout(m, roots, width, scale, rng):
    pairs = {P: [], Q: []}
    odd_slots = {P: [], Q: []}
    for axis, value in enumerate(roots):
        plane = P if axis in P else Q
        sign = -1 if value < 0 else 1
        for unit in _pieces(abs(value) // 2, isqrt(width), isqrt(scale)):
            factor = isqrt(scale) if unit >= isqrt(scale) else 1
            block = _inflate(_sum_block(unit // factor, axis, sign), factor ** 2, plane)
            pairs[plane].append((block, block))
        if value % 2:
            odd_slots[plane].append((axis, sign))

    for plane in (P, Q):
        if len(odd_slots[plane]) == 2:
            first, second = odd_slots[plane]
            pairs[plane].append(((first,), (second,)))
            odd_slots[plane].clear()
    if m % 2:
        centers = odd_slots[Q]
    else:
        centers = [(Q[0], 1), (Q[0], -1)]
    used = len(centers) + sum(2 * len(left) for blocks in pairs.values() for left, _ in blocks)
    slack = m - used
    if slack < 0 or slack % 2:
        return None
    run = 4 * (slack // (24 * width))
    if not run:
        return None
    for size in _pieces((slack - 6 * run * width) // 2, width, scale):
        factor = scale if size >= scale else 1
        outer = tuple((Q[i], s) for i, s in _block(size // factor))
        block = _inflate(outer, factor, Q)
        pairs[Q].append((block, _neg(block)))

    # Each pair is placed in the interior of two reflected runs in the opposite plane.
    if max(map(len, pairs.values())) > run - 1:
        return None
    gaps = dict(enumerate(pairs[Q]))
    gaps.update(enumerate(pairs[P], start=run))
    g = _block(width // scale)
    h = _mate(g)
    phases = {}
    for plane in (P, Q):
        pair = [_inflate(tuple((plane[i], s) for i, s in block), scale, plane)
                for block in (g, h)]
        phases[plane] = pair + [_neg(block) for block in pair]
    half = [P] * run + [Q] * run + [P] * run
    planes = half + half[::-1]
    phase_indices = [j % 4 for j in range(len(planes))]
    if rng is not None:
        for plane in (P, Q):
            for kind in (0, 1):
                positions = [j for j, p in enumerate(planes) if p == plane and j % 2 == kind]
                choices = [phase_indices[j] for j in positions]
                rng.shuffle(choices)
                for j, choice in zip(positions, choices, strict=True):
                    phase_indices[j] = choice
    large = [phases[p][idx] for p, idx in zip(planes, phase_indices, strict=True)]
    blocks = [(centers[0],)]
    for j in range(len(half)):
        blocks.append(large[j])
        if j in gaps:
            blocks.append(gaps[j][0])
    blocks.extend((c,) for c in centers[1:])
    for j in reversed(range(len(half))):
        if j in gaps:
            blocks.append(gaps[j][1])
        blocks.append(large[-1 - j])
    return blocks


def replay(roots, width):
    m = sum(r * r for r in roots)
    word, width = build(m, roots, width)
    zone = correlations(word, range(1, width + 1))
    reflected = all((word[j][0] in P) == (word[-j][0] in P) for j in range(m))
    if any(zone.values()) or not reflected:
        raise ArithmeticError("direct cyclic replay failed")
    return {"length": m, "sums": coordinate_sums(word), "zero_lags": [1, width],
            "reflection_verified": reflected, "correlation_at_twice_width":
            correlations(word, (2 * width,))[2 * width]}


if __name__ == "__main__":
    import json

    print(json.dumps([replay((61, -1, 3, 4), 16), replay((57, -6, 4, -5), 16)], indent=2))
