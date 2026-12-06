"""Identify donor rows and their phases from prescribed physical anchor columns."""

from dataclasses import dataclass
from itertools import permutations
from math import perm
from operator import index

from .quaternary_fiber_selection import _word
from .quaternary_tail_candidates import _prefix_rows


@dataclass(frozen=True)
class DonorAnchorMatch:
    """A full donor in input row order, with the literal anchors moved to the front."""

    donor: tuple
    selected: tuple
    anchor_columns: tuple
    anchor_phases: tuple
    row_phases: tuple
    correspondences_for_gauge: int


def _labels(entries, length, width, name):
    if entries is None:
        return (None,)*length
    try:
        result = tuple(None if entry is None else index(entry) for entry in entries)
    except TypeError as exc:
        raise ValueError(f"{name} must contain integer indices or None") from exc
    fixed = [i for i in result if i is not None]
    if (len(result) != length or len(set(fixed)) != len(fixed)
            or any(i < 0 or i >= width for i in fixed)):
        raise ValueError(f"{name} needs one distinct in-range label per fixed position")
    return result


def _matching_rows(source_keys, target_keys, fixed):
    """Stream all injections within signature classes, fixing supplied labels."""
    assigned = list(fixed)
    used = {i for i in fixed if i is not None}
    available = {}
    for i, key in enumerate(source_keys):
        if i not in used:
            available.setdefault(key, []).append(i)
    demand = {}
    for p, (key, i) in enumerate(zip(target_keys, fixed)):
        if i is None:
            demand.setdefault(key, []).append(p)
        elif source_keys[i] != key:
            return
    blocks = []
    count = 1
    for key, positions in demand.items():
        labels = available.get(key, ())
        if len(labels) < len(positions):
            return
        if len(labels) == 1:
            assigned[positions[0]] = labels[0]
        else:
            count *= perm(len(labels), len(positions))
            blocks.append((positions, labels))
    if not blocks:
        yield tuple(assigned), count
        return

    # A direct product of permutation iterators would first materialize
    # every permutation of each class. Keep only the active iterators.
    level = 0
    choices = [None]*len(blocks)
    while level >= 0:
        positions, labels = blocks[level]
        if choices[level] is None:
            choices[level] = permutations(labels, len(positions))
        choice = next(choices[level], None)
        if choice is None:
            choices[level] = None
            level -= 1
            continue
        for p, i in zip(positions, choice):
            assigned[p] = i
        if level+1 == len(blocks):
            yield tuple(assigned), count
        else:
            level += 1


def iter_donor_anchor_matches(donor, anchors, *, selected=None, anchor_columns=None,
                              require_separating=False):
    """Yield all row correspondences and gauges consistent with one bank's anchors.

    Entries use exponents 0..3. The r-by-k anchor matrix lists the k physical
    anchor columns on this bank's r rows, in their physical order. It need
    not be orthogonal on this restriction. Both selected (r donor row labels)
    and anchor_columns (k original donor column labels) may contain None or
    be omitted entirely. Distinct fixed indices are required in each list.

    Each result retains original donor row labels. The matched anchor columns
    move to positions 0..k-1 with their displayed anchor_phases; other columns
    follow in original order. The first anchor phase is zero, unselected
    rows have phase zero, and donor[selected[p]][:k] equals anchors[p] in
    the returned square. The count is the number of row injections for this
    ordered list of columns and relative phases. Equivalent donor symmetries
    may yield different labeled outputs. Set require_separating=True to skip
    any guess that does not distinguish all donor row signatures. Then every
    column tuple gives at most w matches and no ambiguous injections are tried.

    For a bank with no physical rows, give a (0,k) array or k anchor_columns
    (None allowed). Its unconstrained gauges are represented once.
    """
    source, width = _prefix_rows(donor, None, minimum_width=1)
    if len(source) != width:
        raise ValueError("the donor must be square")
    shape = getattr(anchors, "shape", None)
    if shape is not None and len(shape) != 2:
        raise ValueError("supply a rectangular matrix of anchor entries")
    try:
        proposed = None if anchor_columns is None else tuple(anchor_columns)
        anchor_rows = anchors.tolist() if shape is not None else anchors
        observed = tuple(_word(row) for row in anchor_rows)
    except TypeError as exc:
        raise ValueError("supply a rectangular matrix of anchor entries") from exc
    if observed:
        k = len(observed[0])
    elif shape is not None:
        k = shape[1]
    elif proposed is not None:
        k = len(proposed)
    else:
        raise ValueError("an empty bank needs the number of anchor columns")
    if not 1 <= k <= width or len(observed) > width or any(len(row) != k for row in observed):
        raise ValueError("supply at most w physical rows and between one and w anchor columns")
    fixed = _labels(selected, len(observed), width, "selected")
    col_labels = _labels(proposed, k, width, "anchor_columns")
    taken = set(col_labels)
    available = tuple(i for i in range(width) if i not in taken)
    target_keys = tuple(tuple((e-row[0]) % 4 for e in row[1:]) for row in observed)
    reference = next((p for p,i in enumerate(fixed) if i is not None), 0)
    if observed:
        references = range(width) if fixed[reference] is None else (fixed[reference],)
    remaining = col_labels.count(None)
    for fill in permutations(available, remaining):
        values = iter(fill)
        columns = tuple(next(values) if j is None else j for j in col_labels)
        used = set(columns)
        order = columns + tuple(j for j in range(width) if j not in used)
        if not observed:
            rows = tuple(tuple(row[j] for j in order) for row in source)
            yield DonorAnchorMatch(rows, (), columns, (0,)*k, (0,)*width, 1)
            return

        source_keys = tuple(tuple((row[j]-row[columns[0]]) % 4 for j in columns[1:])
                            for row in source)
        if require_separating and len(set(source_keys)) != width:
            continue
        # The relative column phases are forced by any one proposed donor
        # label for a reference row. Repeated signatures give the same phases.
        shifts = dict.fromkeys(tuple((a-b) % 4 for a,b in zip(
            target_keys[reference], source_keys[i])) for i in references)
        for shift in shifts:
            requested = tuple(tuple((a-b) % 4 for a,b in zip(key, shift)) for key in target_keys)
            col_phases = (0,) + shift
            all_phases = col_phases + (0,)*(width-k)
            for labels, count in _matching_rows(source_keys, requested, fixed):
                row_phases = [0]*width
                for i, target in zip(labels, observed):
                    row_phases[i] = (target[0]-source[i][columns[0]]) % 4
                rows = tuple(tuple((row[j]+phase+rho) % 4 for j,phase in zip(order, all_phases))
                             for row,rho in zip(source, row_phases))
                yield DonorAnchorMatch(rows, labels, columns, col_phases, tuple(row_phases), count)


def separating_donor_columns(donors):
    """Greedily separate all pairs of rows in each column-aligned full donor.

    The returned physical positions distinguish the projective row signatures
    within each donor. This assumes common physical column labels are already
    known. With four donors of width w at most min(w, ceil(2 log2 w)+2)
    positions suffice. The first column is chosen first; ties use input order.
    """
    banks = []
    width = None
    for donor in donors:
        rows, width = _prefix_rows(donor, width, minimum_width=1)
        if len(rows) != width:
            raise ValueError("the donors must be full squares of a common width")
        banks.append(rows)
    if not banks:
        raise ValueError("supply at least one full donor")
    chosen, remaining = [0], list(range(1, width))
    groups = [(bank, tuple(range(width))) for bank in banks if width > 1]
    while groups:
        best_score = None
        for j in remaining:
            score = 0
            for bank, group in groups:
                counts = [0]*4
                for i in group:
                    phase = (bank[i][j]-bank[i][0]) % 4
                    score += counts[phase]
                    counts[phase] += 1
            if best_score is None or score < best_score:
                best, best_score = j, score
        chosen.append(best)
        remaining.remove(best)
        next_groups = []
        for bank, group in groups:
            buckets = [[], [], [], []]
            for i in group:
                buckets[(bank[i][best]-bank[i][0]) % 4].append(i)
            next_groups.extend((bank, bucket) for bucket in buckets if len(bucket) > 1)
        groups = next_groups
    return tuple(chosen)
