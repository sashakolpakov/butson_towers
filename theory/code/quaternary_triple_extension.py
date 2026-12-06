"""A linear-time fourth-row construction for every supplied orthogonal triple."""

from functools import cache
from itertools import permutations, product
from operator import index

from .quaternary_matching_rows import MatchingRowPool
from .quaternary_tail_candidates import _prefix_rows


# The first three rows specify the local type profile. Remaining rows form
# its complete square donor. Columns are in lexicographic type order.
_LOCAL_DONORS = (
    ("0000", "1133", "1313", "0220"),
    ("0000", "1133", "1302", "0213"),
    ("000000", "011233", "313201", "002321", "023120", "032102"),
    ("00000000", "00112233", "33120201", "00323121", "02013312",
     "02132031", "02200220", "02321103"),
)


@cache
def _local_profiles():
    profiles = {}
    for strings in _LOCAL_DONORS:
        rows = [tuple(map(int, s)) for s in strings]
        width = len(rows[0])
        for order in permutations(range(3)):
            for sign, a, b in product((1, -1), range(4), range(4)):
                labels = [4*((a + sign*(rows[order[1]][j] - rows[order[0]][j])) % 4)
                          + (b + sign*(rows[order[2]][j] - rows[order[0]][j])) % 4
                          for j in range(width)]
                counts = tuple(labels.count(i) for i in range(16))
                if counts not in profiles:
                    fourth = [(sign*(rows[3][j] - rows[order[0]][j])) % 4
                              for j in range(width)]
                    profiles[counts] = tuple(zip(labels, fourth))
    return profiles


def decompose_triple_profile(counts):
    """Decompose 16 nonnegative bin counts into (atom, multiplicity) pairs.

    Bin 4*a+b represents the column (1, i**a, i**b). A valid profile is a
    sum of the 64 primitive profiles; each has a square donor of width 4, 6
    or 8. Raise ValueError if the input does not encode an orthogonal triple.
    """
    counts = tuple(map(index, counts))
    if len(counts) != 16 or any(value < 0 for value in counts):
        raise ValueError("expected 16 nonnegative triple counts")
    parts = []
    for atom in sorted(_local_profiles(), key=sum):
        copies = min(f // g for f, g in zip(counts, atom) if g)
        if copies:
            parts.append((atom, copies))
            counts = tuple(f - copies*g for f, g in zip(counts, atom))
    if any(counts):
        raise ValueError("counts do not form an orthogonal triple")
    return tuple(parts)


def _site_scores(label):
    # Pack the real and imaginary coordinates of three Gaussian sums in
    # powers of 32. A match compares at most 16 unit terms in total, so
    # equality with zero detects six exact zero coordinates without carries.
    real, imag = (1, 0, -1, 0), (0, 1, 0, -1)
    a, b = divmod(label, 4)
    scores = []
    for phase in range(4):
        score = 0
        for row, exponent in enumerate((0, a, b)):
            difference = (exponent - phase) % 4
            score += (real[difference] + 32*imag[difference]) * 32**(2*row)
        scores.append(score)
    return tuple(scores)


_SITE_SCORES = tuple(_site_scores(label) for label in range(16))


def _phase_sums(labels):
    words = {0: ()}
    for label in labels:
        longer = {}
        for total, phases in words.items():
            for phase, score in enumerate(_SITE_SCORES[label]):
                longer.setdefault(total + score, phases + (phase,))
        words = longer
    return words


@cache
def _balancing_phases(labels):
    """One quaternary word cancelling all three scores on these sites."""
    cut = len(labels) // 2
    left = _phase_sums(labels[:cut])
    for total, right_word in _phase_sums(labels[cut:]).items():
        if -total in left:
            return left[-total] + right_word
    return None


def triple_extension_pool(prefix):
    """Construct a fourth row with minimum total imbalance of the 16 bins.

    The input is three orthogonal rows of fourth-root exponents 0..3. With
    one exception up to symmetry, one site per odd bin suffices. In that
    exception an extra pair in any occupied even bin suffices. At most 12
    sites remain outside opposite pairs at width 2 mod 4, or 16 at any width.
    The pairs and the undivided residual block can rotate independently.
    """
    rows, n = _prefix_rows(prefix, None, 4)
    if len(rows) != 3:
        raise ValueError("exactly three prescribed rows are required")
    sites = [[] for _ in range(16)]
    for j, (p, q, r) in enumerate(zip(*rows)):
        sites[4*((q-p) % 4) + (r-p) % 4].append(j)
    labels = tuple(j for j, group in enumerate(sites) if len(group) % 2)
    phases = _balancing_phases(labels)
    if phases is None:
        extra = next(j for j, group in enumerate(sites) if group and j not in labels)
        labels += (extra, extra)
        phases = _balancing_phases(labels)
        if phases is None:
            raise ArithmeticError("the certified extra pair did not balance the odd bins")

    base = list(rows[0])
    parts = []
    if labels:
        residual = []
        for label, phase in zip(labels, phases):
            j = sites[label].pop()
            base[j] = (base[j] + phase) % 4
            residual.append(j)
        parts.append(tuple(residual))
    for group in sites:
        for j, k in zip(group[::2], group[1::2]):
            base[k] = (base[k] + 2) % 4
            parts.append((j, k))
    phase = base[0]
    return MatchingRowPool(tuple((e-phase) % 4 for e in base),
                           tuple(sorted(parts, key=min)))
