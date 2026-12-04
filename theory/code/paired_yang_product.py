"""Periodic Yang multiplication on odd abelian groups in lexicographic order."""

from __future__ import annotations

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from math import prod


def _group(moduli):
    if not moduli or any(type(n) is not int or n < 1 or n % 2 == 0 for n in moduli):
        raise ValueError("expected positive odd cyclic moduli")
    elements = tuple(product(*(range(n) for n in moduli)))
    return elements, {x: i for i, x in enumerate(elements)}


def _negative_indices(moduli, elements, index):
    return tuple(index[tuple(-a % n for a, n in zip(x, moduli))]
                 for x in elements)


def _check_correlations(moduli, words, scale):
    elements, index = _group(moduli)
    for s in elements:
        total = 0
        for i, x in enumerate(elements):
            j = index[tuple((a + b) % n for a, b, n in zip(x, s, moduli))]
            total += sum(word[i] * word[j] for word in words)
        if total != (0 if any(s) else scale):
            raise ValueError(f"incorrect periodic correlation {total} at shift {s}")


@dataclass(frozen=True)
class PairedSource:
    """Two sign channels on each of two complementary inversion-invariant sets."""

    moduli: tuple[int, ...]
    channels: tuple[tuple[int, ...], ...]

    def __post_init__(self):
        moduli = tuple(self.moduli)
        words = tuple(tuple(w) for w in self.channels)
        elements, index = _group(moduli)
        if len(words) != 4 or any(len(w) != len(elements) for w in words):
            raise ValueError("expected four channels indexed by this group")
        if any(type(v) is not int or v not in (-1, 0, 1) for w in words for v in w):
            raise ValueError("paired channels require ternary integer entries")
        a, b, c, d = words
        for i, j in enumerate(_negative_indices(moduli, elements, index)):
            if not (abs(a[i]) == abs(b[i]) and abs(c[i]) == abs(d[i])
                    and abs(a[i]) + abs(c[i]) == 1):
                raise ValueError("paired channels must have common complementary supports")
            if abs(a[i]) != abs(a[j]):
                raise ValueError("paired support is not invariant about the given center")
        _check_correlations(moduli, words, 2 * len(elements))
        object.__setattr__(self, "moduli", moduli)
        object.__setattr__(self, "channels", words)

    @classmethod
    def from_word(cls, moduli, word, *, axes=(1, 2, 3, 4), center=None):
        """Recenter and pair a signed-axis word. The first two axes form one pair."""
        moduli, word, axes = tuple(moduli), tuple(word), tuple(axes)
        elements, index = _group(moduli)
        if (len(axes) != 4 or any(type(a) is not int for a in axes)
                or set(axes) != {1, 2, 3, 4}):
            raise ValueError("axes must be a permutation of 1,2,3,4")
        if (len(word) != len(elements)
                or any(type(v) is not int or abs(v) not in axes for v in word)):
            raise ValueError("expected one signed axis per group element")
        center = (0,) * len(moduli) if center is None else tuple(center)
        if len(center) != len(moduli) or any(type(c) is not int for c in center):
            raise ValueError("center needs one integer coordinate per cyclic factor")
        channels = [[] for _ in axes]
        for x in elements:
            i = index[tuple((a + c) % n for a, c, n in zip(x, center, moduli))]
            label = axes.index(abs(word[i]))
            sign = 1 if word[i] > 0 else -1
            pair = 2 * (label // 2)
            column = [0] * 4
            column[pair] = sign
            column[pair + 1] = sign if label == pair else -sign
            for w, v in zip(channels, column):
                w.append(v)
        return cls(moduli, tuple(tuple(w) for w in channels))

    @classmethod
    def from_base(cls, words):
        """Interleave BS(k+1,k) on C_(2k+1) and verify its correlation identity."""
        words = tuple(tuple(w) for w in words)
        if len(words) != 4:
            raise ValueError("a base sequence has four binary words")
        k = len(words[2])
        if tuple(map(len, words)) != (k + 1, k + 1, k, k):
            raise ValueError("expected lengths k+1,k+1,k,k")
        if any(type(v) is not int or abs(v) != 1 for w in words for v in w):
            raise ValueError("base words require binary integer signs")
        size = 2 * k + 1
        channels = []
        for i, word in enumerate(words):
            channel = [0] * size
            for j, sign in enumerate(word):
                channel[(2 * j - k + (i >= 2)) % size] = sign
            channels.append(tuple(channel))
        return cls((size,), tuple(channels))


def paired_yang_product(left: PairedSource, right: PairedSource):
    """Return the product moduli and four binary channels for the exact GS order."""
    a, b, c, d = left.channels
    f, g, h, e = right.channels
    lx = _negative_indices(left.moduli, *_group(left.moduli))
    ry = _negative_indices(right.moduli, *_group(right.moduli))
    channels = [[], [], [], []]
    for x, nx in enumerate(lx):
        for y, ny in enumerate(ry):
            column = (
                a[x]*f[ny] + c[x]*g[y] - b[nx]*e[y] + d[x]*h[y],
                b[x]*f[ny] + d[x]*g[ny] + a[nx]*e[y] - c[x]*h[ny],
                a[x]*g[ny] - c[x]*f[y] - b[x]*h[y] - d[nx]*e[y],
                b[x]*g[y] - d[x]*f[y] + a[x]*h[ny] + c[nx]*e[y],
            )
            if any(v not in (-1, 1) for v in column):
                raise ArithmeticError("Yang output is not binary")
            for word, sign in zip(channels, column):
                word.append(sign)
    return left.moduli + right.moduli, tuple(tuple(w) for w in channels)


def _row_bits(word, positions):
    return sum(1 << j for j, pos in enumerate(positions) if word[pos] < 0)


def goethals_seidel_rows(moduli, channels):
    """Return full GS rows as integer masks. Bit j is set for a negative entry."""
    elements, index = _group(moduli)
    width = len(elements)
    if (len(channels) != 4 or any(len(w) != width for w in channels)
            or any(type(v) is not int or v not in (-1, 1) for w in channels for v in w)):
        raise ValueError("expected four binary channels on the product group")
    neg = _negative_indices(moduli, elements, index)
    # A[i,j]=a(j-i). Right multiplication by inversion replaces j with -j.
    # Transposing the underlying convolution negates the displacement.
    full = (1 << width) - 1
    blocks = []
    for x in elements:
        difference = [index[tuple((b - a) % n for a, b, n in zip(x, y, moduli))]
                      for y in elements]
        reflected = [difference[j] for j in neg]
        transposed = [neg[i] for i in reflected]
        a, b, c, d = channels
        main = _row_bits(a, difference)
        br, cr, dr = (_row_bits(w, reflected) for w in (b, c, d))
        bt, ct, dt = (_row_bits(w, transposed) for w in (b, c, d))
        blocks.append(((main, br, cr, dr), (full ^ br, main, full ^ dt, ct),
                       (full ^ cr, dt, main, full ^ bt), (full ^ dr, full ^ ct, bt, main)))
    return tuple(sum(part << (k * width) for k, part in enumerate(parts[block]))
                 for block in range(4) for parts in blocks)


def audit_product(moduli, channels):
    """Check every group shift and every full GS row by exact Hamming distances."""
    rows = goethals_seidel_rows(moduli, channels)
    order = len(rows)
    _check_correlations(moduli, channels, order)
    if any(2 * (a ^ b).bit_count() != order for a, b in combinations(rows, 2)):
        raise ArithmeticError("full Hadamard row Gram failed")
    positive = sum(prod(site) == 1 for site in zip(*channels))
    return {"moduli": tuple(moduli), "order": order, "positive_product_sites": positive,
            "row_pairs_checked": order * (order - 1) // 2}


def controls():
    first = PairedSource.from_base(((1, 1, 1), (1, 1, -1), (1, -1), (1, -1)))
    second = PairedSource.from_base(((1, 1, 1, -1), (1, -1, -1, 1),
                                     (1, 1, 1), (1, -1, 1)))
    periodic = PairedSource.from_word((11,), (1, 2, 3, 1, 4, 3, 3, -4, -1, 4, -1))
    return (first, second), (first, periodic), (periodic, periodic)


@dataclass(frozen=True)
class SignRepair:
    omitted: int
    motions: tuple
    trivial_homometry: bool
    axes: tuple | None
    center: tuple | None
    source: PairedSource | None


def homometric_repairs(moduli, channels):
    """Exhaust all relative translations and whole-group inversions of retained channels.

    The three retained channels are in increasing index order; the first stays fixed.
    A motion (s,e) reads the channel at s+e*x. Global channel signs preserve
    autocorrelations and relabel the Walsh axes, so one sign choice suffices.
    """
    elements, index = _group(moduli)
    width = len(elements)
    if (len(channels) != 4 or any(len(w) != width for w in channels)
            or any(type(v) is not int or v not in (-1, 1) for w in channels for v in w)):
        raise ValueError("expected four binary channels on the product group")
    _check_correlations(moduli, channels, 4*width)
    full_mask = (1 << width) - 1
    motions = {}
    for s in elements:
        for orientation in (1, -1):
            motions[s, orientation] = tuple(
                index[tuple((a + orientation*b) % n for a, b, n in zip(s, x, moduli))]
                for x in elements)
    negative = motions[elements[0], -1]
    shifts = [motions[s, 1] for i, s in enumerate(elements) if i < negative[i]]

    def move(mask, permutation):
        return sum(1 << i for i, j in enumerate(permutation) if (mask >> j) & 1)

    def derivatives(mask):
        return tuple(mask ^ move(mask, shift) for shift in shifts)

    masks = [_row_bits(word, range(width)) for word in channels]
    variants, profiles = [], []
    for mask in masks:
        distinct, counts = {}, Counter()
        for s in elements:
            translated = move(mask, motions[s, 1])
            reversed_word = move(mask, motions[s, -1])
            distinct[translated] = (s, 1)
            distinct[reversed_word] = (s, -1)
            counts[translated ^ reversed_word] += 1
        variants.append({value: (motion, derivatives(value)) for value, motion in distinct.items()})
        profiles.append(counts)
    reflection_matches = tuple(sum(count * profiles[j][value] for value, count in profiles[i].items())
                               for i, j in combinations(range(4), 2))
    repairs = []
    trials = []
    for omitted in range(4):
        first, second, third = (i for i in range(4) if i != omitted)
        first_delta = derivatives(masks[first])
        target = tuple(v.bit_count() for v in derivatives(masks[omitted]))
        weight = masks[omitted].bit_count()
        compared = len(variants[second]) * len(variants[third])
        dc_survivors = 0
        for u, (umotion, u_delta) in variants[second].items():
            prefix = masks[first] ^ u
            pair_delta = tuple(a ^ b for a, b in zip(first_delta, u_delta))
            for v, (vmotion, v_delta) in variants[third].items():
                replacement = prefix ^ v
                if replacement.bit_count() not in (weight, width - weight):
                    continue
                dc_survivors += 1
                if any((a ^ b).bit_count() != t for a, b, t in zip(pair_delta, v_delta, target)):
                    continue
                repaired = list(masks)
                repaired[omitted], repaired[second], repaired[third] = replacement, u, v
                source = None
                chosen_axes = chosen_center = None
                # On a positive-product sign column the two Walsh axis bits
                # are the sign changes from channel 0 to channels 1 and 2.
                low, high = repaired[0] ^ repaired[1], repaired[0] ^ repaired[2]
                for coarse, axes in ((high, (1, 2, 3, 4)), (low, (1, 3, 2, 4)),
                                     (low ^ high, (1, 4, 2, 3))):
                    for center in elements:
                        twice = tuple(2*a % n for a, n in zip(center, moduli))
                        if coarse == move(coarse, motions[twice, -1]):
                            chosen_axes, chosen_center = axes, center
                            break
                    if chosen_center is not None:
                        labels = []
                        for j in range(width):
                            axis = 1 + ((low >> j) & 1) + 2*((high >> j) & 1)
                            labels.append(-axis if (repaired[0] >> j) & 1 else axis)
                        source = PairedSource.from_word(moduli, labels, axes=chosen_axes,
                                                        center=chosen_center)
                        break
                orbit = variants[omitted]
                trivial = replacement in orbit or (replacement ^ full_mask) in orbit
                repairs.append(SignRepair(omitted, (umotion, vmotion), trivial, chosen_axes,
                                          chosen_center, source))
        trials.append((compared, dc_survivors))
    return reflection_matches, tuple(trials), tuple(repairs)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repairs", action="store_true", help="also exhaust the four homometry controls")
    args = parser.parse_args()
    for left, right in controls():
        output = paired_yang_product(left, right)
        print(audit_product(*output))
        if args.repairs:
            profiles, trials, repairs = homometric_repairs(*output)
            print("reflection matches", profiles, "relative placements and DC survivors", trials,
                  "homometric repairs", len(repairs))
    if args.repairs:
        three = PairedSource.from_base(((1, 1), (1, -1), (1,), (1,)))
        five = controls()[0][0]
        profiles, trials, repairs = homometric_repairs(*paired_yang_product(five, three))
        paired = [r for r in repairs if r.source is not None]
        print("C5 x C3 repairs", len(repairs), "paired", len(paired),
              "nontrivial homometries", sum(not r.trivial_homometry for r in repairs))
        if not paired:
            raise ArithmeticError("no paired source in the three-factor control")
        print(audit_product(*paired_yang_product(paired[0].source, three)))
