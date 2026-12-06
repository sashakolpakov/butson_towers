"""Construct quaternary Hadamard row families by ordered-pair fiber replacements."""

from dataclasses import dataclass, field
from itertools import islice, product
from math import gcd
from operator import index

import numpy as np


def _integer(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be an integer")
    try:
        return index(value)
    except TypeError as exc:
        raise ValueError(f"{name} must be an integer") from exc


def _donor(entries, name):
    phases = np.asarray(entries)
    if phases.ndim != 2 or not phases.shape[0] or phases.shape[0] != phases.shape[1]:
        raise ValueError(f"{name} must be a nonempty square")
    if phases.dtype == object:
        phases = np.array([_integer(x, name) for x in phases.flat]).reshape(phases.shape)
    if phases.dtype.kind not in "iu" or np.any(phases < 0) or np.any(phases > 3):
        raise ValueError(f"{name} must use integer fourth-root exponents 0..3")
    phases = phases.astype(np.uint8, copy=False)
    real = np.array([1, 0, -1, 0], dtype=np.int64)[phases]
    imag = np.array([0, 1, 0, -1], dtype=np.int64)[phases]
    size = len(phases)
    if (not np.array_equal(real @ real.T + imag @ imag.T, size * np.eye(size, dtype=int))
            or not np.array_equal(real @ imag.T, imag @ real.T)):
        raise ValueError(f"{name} does not have orthogonal rows")
    return phases


@dataclass(frozen=True, eq=False)
class FiberReplacementFrame:
    """A prepared frame; each optional fiber ID denotes a contiguous group of columns."""

    native: np.ndarray = field(repr=False)
    fiber_count: int
    take: int
    _baseline: np.ndarray = field(repr=False)
    _fiber_size: int
    _optional_start: int

    @property
    def pivot_count(self):
        return len(self._baseline)

    def row(self, pivot, fibers):
        """Return a new exponent row for this zero-based pivot and exactly take fiber IDs."""
        pivot = _integer(pivot, "pivot")
        if not 0 <= pivot < self.pivot_count:
            raise ValueError(f"pivot must be in 0..{self.pivot_count - 1}")
        try:
            indices = [_integer(x, "fiber ID") for x in fibers]
        except TypeError as exc:
            raise ValueError("fibers must be an iterable of integer IDs") from exc
        if len(indices) != self.take:
            raise ValueError(f"choose exactly {self.take} distinct optional fibers per pivot")
        if any(x < 0 or x >= self.fiber_count for x in indices):
            raise ValueError(f"optional fiber IDs must be in 0..{self.fiber_count - 1}")
        if len(set(indices)) != len(indices):
            raise ValueError("duplicate optional fiber ID")
        result = self._baseline[pivot].copy()
        if indices:
            optional = result[self._optional_start:].reshape(self.fiber_count, self._fiber_size)
            optional[indices] ^= 2
        return result

    def frame(self, selections=None):
        """Return all native rows and one row per pivot. Default to the first take fibers."""
        if selections is None:
            selections = [range(self.take)] * self.pivot_count
        else:
            try:
                selections = list(selections)
            except TypeError as exc:
                raise ValueError("supply one selection of fibers per pivot") from exc
        if len(selections) != self.pivot_count:
            raise ValueError(f"supply one selection for each of the {self.pivot_count} pivots")
        extra = [self.row(i, fibers) for i, fibers in enumerate(selections)]
        return np.vstack((self.native, *extra))


def prepare_fiber_replacements(head, first_factor, second_factor, outer_factor, pivot_count):
    """Join the head to selected rows of a tensor donor and prepare the extra row pools.

    Supply four square matrices of integer exponents 0..3 (for 1,i,-1,-i).
    Denote the orders by a,u,v,h. This construction uses a = 2 mod 4, b=uvh>a,
    gcd(u,v)=2 and positive pivot_count <= a. A ValueError gives the missing
    labels, slices, or columns if the ordered-pair construction does not fit.

    Columns of the tail are ordered by (outer column, second column, first
    column), with the first column index varying fastest. Only the a selected
    rows of the order-b tensor donor are built. The returned plan exposes
    its native exponent array, the number of optional fibers and the required
    number to take. Each pivot can independently select any subset of that size.
    """
    a_mat, u_mat, v_mat, h_mat = (
        _donor(entries, name) for entries, name in
        ((head, "head"), (first_factor, "first factor"),
         (second_factor, "second factor"), (outer_factor, "outer factor"))
    )
    a, u, v, h = map(len, (a_mat, u_mat, v_mat, h_mat))
    b = u * v * h
    pivots = _integer(pivot_count, "pivot_count")
    if a % 4 != 2 or b <= a or gcd(u, v) != 2:
        raise ValueError("expected head order a = 2 mod 4, tensor order b > a and gcd(u,v) = 2")
    if not 1 <= pivots <= min(a, u, v):
        raise ValueError(f"pivot_count must be in 1..{min(a, u, v)}")

    # Shortest signed full-fiber combination e*u + f*v = -2.
    u_half, v_half = u // 2, v // 2
    residue = (-pow(u_half, -1, v_half)) % v_half
    candidates = [(e, (-1 - e * u_half) // v_half) for e in (residue, residue - v_half)]
    e, f = min(candidates, key=lambda pair: abs(pair[0]) * u + abs(pair[1]) * v)
    ordinary_u = pivots + int(pivots > 1 and e != 0)
    ordinary_v = pivots + int(pivots > 1 and f != 0)
    if ordinary_u > u or ordinary_v > v:
        raise ValueError("no unused factor label for the companion fibers")
    capacity = (u - ordinary_u) * (v - ordinary_v) * h
    if capacity < a - pivots:
        raise ValueError(f"need {a - pivots} ordinary donor labels; available {capacity}")

    pairs = pivots * (pivots - 1)
    size = (b - a) // 2 + 1
    mandatory = u + pairs * (abs(e) * u + abs(f) * v)
    if mandatory > size:
        raise ValueError(f"mandatory fibers occupy {mandatory} columns; mask size is {size}")
    remaining = size - mandatory
    v_fill = ((remaining // 2) * pow(v_half, -1, u_half)) % u_half
    if v_fill * v > remaining:
        raise ValueError(f"remaining mask size {remaining} is not a sum of whole u- and v-fibers")
    take = (remaining - v_fill * v) // u
    reserved = 1 + 2 * pairs * ((e != 0) + (f != 0)) + (v_fill != 0)
    if reserved > h:
        raise ValueError(f"need {reserved} reserved outer slices; available {h}")
    fiber_count = (h - reserved) * v
    if take > fiber_count:
        raise ValueError(f"need {take} optional fibers; available {fiber_count}")

    native = np.empty((a, a + b), dtype=np.uint8)
    native[:, :a] = (a_mat - a_mat[:, :1]) % 4
    tail = native[:, a:].reshape(a, h, v, u)
    labels = [(i, i, 0) for i in range(pivots)]
    ordinary = product(range(ordinary_u, u), range(ordinary_v, v), range(h))
    labels.extend(islice(ordinary, a - pivots))
    for r, (ul, vl, hl) in enumerate(labels):
        phases = h_mat[hl, :, None, None] + v_mat[vl, None, :, None] + u_mat[ul, None, None, :]
        tail[r] = (phases - phases[0, 0, 0] + (0 if r < pivots else 3)) % 4

    mask = np.zeros((h, v, u), dtype=bool)
    mask[0, 0, :] = True
    slab = 1
    edits = []
    for i, j in product(range(pivots), repeat=2):
        if i == j:
            continue
        for factor, count in enumerate((e, f)):
            if not count:
                continue
            # Use parallel fibers in a private slice of each kind.
            chosen = slice(0, abs(count))
            cross_section = (chosen, slice(None)) if factor == 0 else (slice(None), chosen)
            target = (slab, *cross_section)
            companion = (slab + 1, *cross_section)
            mask[target if i > j else companion] = True
            edits.append((i, j, factor, 2 if count < 0 else 0, target, companion))
            slab += 2
    if v_fill:
        mask[slab, :, :v_fill] = True

    baseline = np.empty((pivots, a + b), dtype=np.uint8)
    baseline[:, :a] = native[:pivots, :a]
    baseline[:, 0] = 1
    extra_tail = baseline[:, a:].reshape(pivots, h, v, u)
    extra_tail[:] = (tail[:pivots] + 2 * mask.astype(np.uint8)) % 4
    extra_tail[:, 0, 0, 0] = 1
    for i, j, factor, orientation, target, companion in edits:
        extra_tail[i][target] = (tail[j][target] + orientation) % 4
        if factor == 0:
            extra_tail[i][companion] = u_mat[pivots, :]
        else:
            extra_tail[i][companion] = v_mat[pivots, :, None]

    tail ^= 2  # Native joined rows use the negative of the phased donor rows.
    native.setflags(write=False)
    baseline.setflags(write=False)
    return FiberReplacementFrame(native, fiber_count, take, baseline, u, a + reserved * u * v)
