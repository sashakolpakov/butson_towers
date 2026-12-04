"""Four binary rows from singleton wraps, with prescribed sums and a terminal zero zone."""

from argparse import ArgumentParser
from dataclasses import dataclass
from operator import index
from random import Random


@dataclass(frozen=True)
class Readout:
    length: int
    rows: tuple[int, int, int, int]  # Bit t is one when entry t is negative.
    pivot: int
    window: int  # Number of guaranteed zero lags ending at (length - 1) // 2.


def build(length, sums, *, first_parity=0, seed=0):
    """Construct a folded readout. Small lengths can exhaust the sign capacities."""
    length = index(length)
    sums = tuple(map(index, sums))
    if length <= 0 or length % 2 == 0:
        raise ValueError("length must be a positive odd integer")
    if (len(sums) != 4 or any(s % 2 == 0 for s in sums)
            or sum(s * s for s in sums) != 4 * length):
        raise ValueError("expected four odd sums with squared norm four times the length")
    if first_parity not in (0, 1):
        raise ValueError("first_parity must be zero or one")
    r = length // 2
    parities = (first_parity, (r - first_parity) % 2)
    centre = tuple(1 if (s - 1) // 2 % 2 == parities[i // 2] else -1
                   for i, s in enumerate(sums))
    differences = [s - c for s, c in zip(sums, centre)]
    totals = []
    for left, right in (differences[:2], differences[2:]):
        totals.extend(((left + right) // 4, (left - right) // 4))
    centre_axes = (int(centre[0] != centre[1]), int(centre[2] != centre[3]))
    first_total = totals[centre_axes[0]]
    second_total = totals[2 + centre_axes[1]]
    pivot = 1 if first_total % 2 else 2

    split = r // 2
    if split % 2 != first_parity:
        split -= 1
    run = 2 * pivot
    # Each repetition supplies 'run' centre-axis sites in each plane. At most
    # six signs will be prescribed to cancel the terms at the start of the zone.
    needed = max(abs(first_total), abs(second_total)) + 12
    repetitions = (needed + run - 1) // run
    prefix = split - 2 * run * repetitions
    if prefix < 2 * pivot or r - split <= 2 * pivot:
        raise ValueError("length too small for the prefix, alternating runs and suffix")
    mask = [False] + [True] * prefix
    mask.extend(([False] * run + [True] * run) * repetitions)
    mask.extend([False] * (r - split))

    # The exceptional pair {pivot,t} meets the two folded distances below.
    flags = [0] * (r + 1)
    for t in range(1, r + 1):
        if mask[t] and t != pivot:
            flags[abs(t - pivot)] ^= 1
            flags[min(t + pivot, length - t - pivot)] ^= 1

    sites = [[] for _ in totals]
    axes = [(0, 0)]
    for t in range(1, r + 1):
        plane = 0 if mask[t] else 1
        relative = 1 ^ flags[t]
        first = centre_axes[0] ^ relative
        second = centre_axes[1] ^ relative ^ (t == pivot)
        axes.append((first, second))
        sites[2 * plane + axes[t][plane]].append(t)

    first_zero = (r + 1) // 2
    fixed = {pivot: 1}
    for lag in range(first_zero, split + pivot + 1):
        source = lag - pivot
        # In coordinates relative to the two centre axes, q_pivot and p_pivot
        # occupy opposite axes. This is (q_pivot - p_pivot) dot p_source.
        source_sign = fixed.setdefault(source, 1)
        coefficient = -1 if axes[source][0] == axes[pivot][0] else 1
        centre_sign = centre[0] if mask[lag] else centre[2]
        fixed[lag] = centre_sign * coefficient * fixed[pivot] * source_sign

    signs = [-1] * (r + 1)
    for t, sign in fixed.items():
        signs[t] = sign
    rng = Random(seed)
    for group, total in zip(sites, totals):
        free = [t for t in group if t not in fixed]
        total -= sum(fixed[t] for t in group if t in fixed)
        count = len(free)
        if (count - total) % 2:
            raise ArithmeticError("mask has an incorrect axis occupancy parity")
        if count < abs(total):
            raise ValueError("length too small for the prescribed axis sums in this mask")
        rng.shuffle(free)
        for t in free[:(count + total) // 2]:
            signs[t] = 1

    packed = [bytearray((length + 7) // 8) for _ in centre]

    def put(t, column):
        for row, value in zip(packed, column):
            if value < 0:
                row[t // 8] |= 1 << (t % 8)

    put(0, centre)
    for t in range(1, r + 1):
        first, second = axes[t]
        s = signs[t]
        a = -s if first else s
        b = -s if second else s
        put(t, (s, a, s, b))
        reflected = 1 if mask[t] else -1
        put(length - t, (reflected * s, reflected * a, -reflected * s, -reflected * b))
    return Readout(length, tuple(int.from_bytes(row, "little") for row in packed),
                   pivot, r - first_zero + 1)


def audit(length, rows):
    """Recover row sums and all distinct physical cyclic correlations, starting at lag zero."""
    rows = tuple(rows)
    if (length <= 0 or len(rows) != 4
            or any(row < 0 or row.bit_length() > length for row in rows)):
        raise ValueError("expected four binary row masks fitting the given positive length")
    low_bits = (1 << length) - 1
    sums = tuple(length - 2 * row.bit_count() for row in rows)
    correlations = [4 * length]
    for lag in range(1, length // 2 + 1):
        different = 0
        for row in rows:
            rotated = ((row << lag) & low_bits) | (row >> (length - lag))
            different += (rotated ^ row).bit_count()
        correlations.append(4 * length - 2 * different)
    return sums, tuple(correlations)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("length", type=int)
    parser.add_argument("sums", type=int, nargs=4)
    parser.add_argument("--first-parity", type=int, choices=(0, 1), default=0)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    word = build(args.length, args.sums, first_parity=args.first_parity, seed=args.seed)
    sums, correlations = audit(word.length, word.rows)
    first_zero = len(correlations) - word.window
    if (sums != tuple(args.sums) or any(value % 8 for value in correlations[1:])
            or any(correlations[first_zero:])):
        raise ArithmeticError("the physical cyclic correlation or margin audit failed")
    print(f"length={word.length} sums={sums} pivot={word.pivot} "
          f"terminal_zero_lags={word.window} max_abs_sidelobe={max(map(abs, correlations[1:]))}")


if __name__ == "__main__":
    main()
