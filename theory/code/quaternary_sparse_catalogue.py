"""Exact completion from a catalogue of eligible fourth-root columns."""

from dataclasses import dataclass
from itertools import combinations, product
from operator import index

from sympy import Matrix

from .quaternary_fiber_selection import _word
from .quaternary_tail_candidates import _inner, _prefix_rows


@dataclass(frozen=True)
class SparseCatalogueResult:
    forced_zero: tuple
    core: tuple
    free_indices: tuple | None
    chosen: tuple | None
    square: tuple | None

    @property
    def affine_nullity(self):
        return None if self.free_indices is None else len(self.free_indices)


def _indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def _probe_zeros(neighbors):
    witnesses = {neighbors[i] & neighbors[j] for i,j in combinations(range(len(neighbors)), 2)
                 if not (neighbors[i] >> j) & 1}
    active = (1 << len(neighbors))-1
    while True:
        remove = 0
        for witness in witnesses:
            common = witness & active
            if common and common & (common-1) == 0:
                remove |= common
        if not remove:
            return active
        active &= ~remove


def _fractional_core(neighbors, active):
    while active:
        vertices = tuple(_indices(active))
        strong = [mask & active for mask in neighbors]
        for i,j in combinations(vertices, 2):
            common = neighbors[i] & neighbors[j] & active
            if common & (common-1):
                strong[i] |= 1 << j
                strong[j] |= 1 << i
        remove = 0
        for i in vertices:
            others = neighbors[i] & active
            triangle = False
            while others and not triangle:
                bit = others & -others
                others ^= bit
                adjacent = strong[bit.bit_length()-1] & others
                triangle = any(strong[k] & adjacent for k in _indices(adjacent))
            if not triangle:
                remove |= 1 << i
        if not remove:
            break
        active &= ~remove
    return active


def solve_sparse_catalogue(prefix, candidates, *, counts=()):
    """Find an orthogonal completion from the given labeled columns, or certify absence.

    Prefix and candidates are lists of exponent columns (entries 0..3) at
    N = 2 mod 4. The fixed orthogonal prefix must be nonempty. Every candidate
    must be eligible, and no two may be fourth-root multiples of each other.
    Each optional (indices, count) requires exactly count chosen labels from
    that subset. The result.square is a row-major square with prefix columns
    first, followed by result.chosen in input order; None means no solution
    within this catalogue and its counts.

    forced_zero records weights ruled out using pairs of orthogonal probes.
    core contains every possible nonintegral positive weight and the support
    of every real dependence of the outer products. Columns outside core can
    still be selected with weight one. free_indices are the free binary choices
    after exact affine elimination (None for inconsistent real equations).
    The search tests at most 2**affine_nullity choices; an empty core needs
    no binary branching.
    """
    fixed, n = _prefix_rows(prefix, None, minimum_width=2)
    if not fixed or n % 4 != 2:
        raise ValueError("supply a nonempty orthogonal prefix at a width 2 modulo 4")
    words = tuple(_word(col) for col in candidates)
    if any(len(col) != n for col in words):
        raise ValueError("all candidate columns must have the prefix width")
    if any(_inner(col, native) for col in words for native in fixed):
        raise ValueError("every candidate must be perpendicular to the fixed prefix")
    types = {tuple((e-col[0]) % 4 for e in col) for col in words}
    if len(types) != len(words):
        raise ValueError("the candidate projective lines must be distinct")
    quotas = []
    for labels, target in counts:
        labels, target = tuple(map(index, labels)), index(target)
        if len(set(labels)) != len(labels) or any(i<0 or i>=len(words) for i in labels):
            raise ValueError("count labels must be distinct and in range")
        if target < 0:
            raise ValueError("a required count must be nonnegative")
        quotas.append((set(labels), target))

    k = len(words)
    neighbors = [0]*k
    gram = [[0]*k for _ in words]
    for i in range(k):
        gram[i][i] = n*n
        for j in range(i):
            z = _inner(words[i], words[j])
            if z:
                neighbors[i] |= 1 << j
                neighbors[j] |= 1 << i
                gram[i][j] = gram[j][i] = int(z.x)**2+int(z.y)**2
    active = _probe_zeros(neighbors)
    kept = tuple(_indices(active))
    zero = tuple(i for i in range(k) if not ((active >> i) & 1))
    core = tuple(_indices(_fractional_core(neighbors, active)))

    # Normal equations plus the trace test enforce equality to the full
    # target, including its component perpendicular to the catalogue span.
    missing = n-len(fixed)
    equations = [[gram[i][j] for j in kept]+[n*n] for i in kept]
    equations.append([1]*len(kept)+[missing])
    equations.extend([int(i in labels) for i in kept]+[target] for labels,target in quotas)
    reduced, pivots = Matrix(equations).to_DM().rref()
    if len(kept) in pivots:
        return SparseCatalogueResult(zero, core, None, None, None)
    reduced = reduced.to_Matrix()
    free = tuple(j for j in range(len(kept)) if j not in pivots)
    free_ids = tuple(kept[j] for j in free)
    for trial in product((0,1), repeat=len(free)):
        weights = [0]*len(kept)
        for j,v in zip(free, trial):
            weights[j] = v
        for row,j in enumerate(pivots):
            weights[j] = reduced[row,-1]-sum(reduced[row,h]*v for h,v in zip(free, trial))
            if weights[j] not in (0,1):
                break
        else:
            chosen = tuple(i for i,v in zip(kept,weights) if v)
            mask = sum(1 << i for i in chosen)
            if (len(chosen) != missing or any(neighbors[i] & mask for i in chosen)
                    or any(sum(i in labels for i in chosen) != target for labels,target in quotas)):
                raise ArithmeticError("binary weights failed the exact column or count check")
            square = tuple(zip(*(fixed+tuple(words[j] for j in chosen))))
            return SparseCatalogueResult(zero, core, free_ids, chosen, square)
    return SparseCatalogueResult(zero, core, free_ids, None, None)
