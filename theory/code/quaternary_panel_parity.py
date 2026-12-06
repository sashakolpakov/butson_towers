"""The ramified-prime test for recovering a square block of fourth-root rows."""

from dataclasses import dataclass
from itertools import combinations

from .quaternary_four_bank_profiles import _read_bank
from .quaternary_panel_gluing import _rows
from .quaternary_tail_candidates import _inner


@dataclass(frozen=True)
class SaturatedPanelParity:
    left_relation: tuple[int, ...]
    missing_mask: tuple[int, ...]
    retained_weights: tuple[int, ...]
    right_relation: tuple[int, ...]
    column_residues: tuple[int, ...]
    phase_components: tuple[tuple[int, ...], ...]
    component_bits: tuple[int, ...]

    @property
    def passes(self):
        return not any(self.column_residues)

    @property
    def feasible_after_phasing(self):
        return self.passes or (all(self.column_residues) and any(self.component_bits))


def _bits(values):
    return sum(int(value & 1) << j for j, value in enumerate(values))


def _unpack(bits, width):
    return tuple((bits >> j) & 1 for j in range(width))


def _unique_null(rows, width):
    """Find the only nonzero binary null vector, returning None at other ranks."""
    basis = {}
    for row in rows:
        while row:
            j = row.bit_length() - 1
            if j not in basis:
                basis[j] = row
                break
            row ^= basis[j]
    if len(basis) != width - 1:
        return None
    vector = 1 << next(j for j in range(width) if j not in basis)
    for j in sorted(basis):
        if (vector & basis[j]).bit_count() % 2:
            vector |= 1 << j
    return vector


def _components(left):
    neighbors = [[] for _ in left]
    for i, j in combinations(range(len(left)), 2):
        if _inner(left[i], left[j]):
            neighbors[i].append(j)
            neighbors[j].append(i)
    visited = set()
    result = []
    for start in range(len(left)):
        if start in visited:
            continue
        stack, component = [start], []
        visited.add(start)
        while stack:
            i = stack.pop()
            component.append(i)
            for j in neighbors[i]:
                if j not in visited:
                    stack.append(j)
                    visited.add(j)
        result.append(tuple(sorted(component)))
    return tuple(result)


def saturated_panel_parity(missing_left, retained_left, retained_right):
    """Check that the forced right entries are 1 modulo 1+i in the local ring.

    Supply integer fourth-root exponents for t omitted left rows of width t,
    w=t+2 retained left rows, and their w-by-w right parts, with t positive
    and even. The left columns must be perpendicular and the joined retained
    rows perpendicular. The square of omitted left entries must have determinant
    of (1+i)-valuation t. All these hypotheses are checked exactly.

    A nonzero residue vector labels the failing right columns. It equals the
    reported right relation. Within each such column, missing_mask labels
    the entries divisible by 1+i. Rotating the retained right rows of component j
    by i toggles every column residue when component_bits[j] is one. Passing
    tests only this Gaussian prime; other prime denominators can still remain.
    Component indices refer to retained rows in their original order.
    """
    missing, left, right = map(_rows, (missing_left, retained_left, retained_right))
    t = len(missing)
    w = t + 2
    if t < 2 or t % 2 or len(missing[0]) != t:
        raise ValueError('the omitted left panel must be square of positive even width t')
    if len(left) != w or len(right) != w or len(left[0]) != t or len(right[0]) != w:
        raise ValueError('expected t+2 retained rows with respective left and right widths t and t+2')
    _read_bank(zip(*(missing + left)), t + w)
    _read_bank((a + b for a, b in zip(left, right)), t + w)

    # Carry row phases into both panels. Only left columns are subsequently
    # rephased to make the designated missing row all ones.
    right = tuple(tuple((b - a[0]) % 4 for b in row) for a, row in zip(left, right))
    pivot = missing[0]
    native = tuple(tuple((a - row[0] - b + pivot[0]) % 4 for a, b in zip(row, pivot))
                   for row in missing + left)
    interior = [row[1:] for row in native[1:t]]
    ell = _unique_null(map(_bits, interior), t - 1)
    eta = _unique_null(map(_bits, zip(*interior)), t - 1)
    if ell is None or eta is None:
        raise ValueError('the omitted determinant must have (1+i)-valuation t')
    # The next residue of det((F_interior-1)/(1+i)) is the high phase
    # bit summed on the rectangle selected by its left and right null vectors.
    carry = sum((ell & _bits(e // 2 for e in row)).bit_count()
                for i, row in enumerate(interior) if eta & (1 << i))
    if carry % 2 == 0:
        raise ValueError('the omitted determinant must have (1+i)-valuation t')

    q = tuple((ell & _bits(row[1:])).bit_count() % 2 for row in native[t:])
    v = tuple(map(_bits, right))
    full = (1 << w) - 1
    residual = full if ell.bit_count() % 2 else 0
    for weight, row in zip(q, v):
        if weight:
            residual ^= row
    relation = _unique_null([full, *(row ^ v[0] for row in v[1:])], w)
    if relation is None or residual not in (0, relation):
        raise ArithmeticError('saturated panel identities failed')
    components = _components(native[t:])
    coeffs = tuple(sum(q[r] for r in component) % 2 for component in components)
    missing_mask = (eta.bit_count() % 2,) + _unpack(eta, t-1)
    return SaturatedPanelParity(_unpack(ell, t-1), missing_mask, q, _unpack(relation, w),
                                _unpack(residual, w), components, coeffs)
