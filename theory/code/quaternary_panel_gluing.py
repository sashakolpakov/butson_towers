"""Join two matched fourth-root row lists by relative phases and local repairs."""

from collections import deque
from dataclasses import dataclass
from itertools import product
from operator import index

from sympy import I, Integer, Matrix

from .quaternary_fiber_selection import _word
from .quaternary_panel_phases import find_panel_component_phases
from .quaternary_prefix_completion import complete_quaternary_prefix
from .quaternary_tail_candidates import _inner


@dataclass(frozen=True)
class GluedPanels:
    square: tuple
    repaired_indices: tuple
    left_preserved: bool


def _rows(panel):
    if hasattr(panel, "tolist"):
        panel = panel.tolist()
    rows = tuple(_word(row) for row in panel)
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("supply a nonempty rectangular fourth-root panel")
    return rows


def _constraints(left, right):
    edges = [[] for _ in left]
    impossible = []
    for i in range(len(left)):
        for j in range(i):
            a, b = _inner(left[i], left[j]), _inner(right[i], right[j])
            if not a and not b:
                continue
            # The unknown on the right panel is i**phase.  We need
            # i**(phase[i]-phase[j]) * b = -a, using exact integer pairs.
            x, y = b.x, b.y
            rotations = ((x, y), (-y, x), (-x, -y), (y, -x))
            if not b or (-a.x, -a.y) not in rotations:
                impossible.append((j, i))
                continue
            difference = rotations.index((-a.x, -a.y))
            edges[j].append((i, difference))
            edges[i].append((j, -difference))
    return edges, impossible


def _phase_assignment(edges, impossible, deleted):
    for i, j in impossible:
        if i not in deleted and j not in deleted:
            return None, (i, j)
    phases = {}
    parents = {}
    for start in range(len(edges)):
        if start in deleted or start in phases:
            continue
        phases[start] = 0
        parents[start] = None
        stack = [start]
        while stack:
            i = stack.pop()
            for j, difference in edges[i]:
                if j in deleted:
                    continue
                value = (phases[i] + difference) % 4
                if j not in phases:
                    phases[j], parents[j] = value, i
                    stack.append(j)
                elif phases[j] != value:
                    # Only the tree path between i and j belongs to the
                    # inconsistent cycle. A valid deletion must hit that path.
                    ancestors = {}
                    v = i
                    while v is not None:
                        ancestors[v] = len(ancestors)
                        v = parents[v]
                    branch = []
                    v = j
                    while v not in ancestors:
                        branch.append(v)
                        v = parents[v]
                    path = tuple(ancestors)[:ancestors[v]+1]
                    return None, path + tuple(branch)
    return phases, ()


_UNITS = (1, I, -1, -I)


def _literal(rows):
    return Matrix([[_UNITS[e] for e in row] for row in rows])


def _recover_left(left, kept_right, kept, deleted):
    """Recover missing right entries when the given left rows determine them."""
    left_missing = _literal([left[i] for i in deleted])
    _, pivots = left_missing.rref()
    if len(pivots) != len(deleted):
        return None
    left_square = left_missing[:, list(pivots)]
    selected = _literal([tuple(left[i][j] for j in pivots) for i in kept])
    missing = (-left_square.H.inv() * selected.H * _literal(kept_right)).applyfunc(
        lambda entry: entry.expand())
    if any(entry not in _UNITS for entry in missing):
        return None
    completed = [None] * len(left)
    for i, right in zip(kept, kept_right):
        completed[i] = left[i] + right
    for i, row in zip(deleted, missing.tolist()):
        completed[i] = left[i] + tuple(_UNITS.index(e) for e in row)
    # Only d pivot equations were used. Check every missing row exactly.
    if any(_inner(completed[i], completed[j]) for i in deleted
           for j in range(len(left)) if j != i):
        return None
    return tuple(completed)


def glue_quaternary_panels(left, right, *, max_repairs=3, repair_groups=None):
    """Construct a full square from matched rows if all but <=3 can be phased.

    Supply two labeled N-row panels of positive widths summing to N, with
    integer exponents of i. N must be 2 modulo 4 and at least 6. Rows used
    without repair keep their entire left part and may rotate their right
    part. Other rows may be replaced. Return None exactly if no permitted
    deletion makes the relative phases consistent. If repair_groups supplies
    one group label per row, all deletions must belong to the same group.
    No search over row
    correspondences is assumed. The returned square is in input label order.

    When a small pivot system recovers the omitted rows using their original
    left entries, prefer that endpoint. Otherwise use three-row completion.
    left_preserved records literal equality for the actual returned square.
    """
    a, b = _rows(left), _rows(right)
    n = len(a)
    if len(b) != n or len(a[0]) + len(b[0]) != n or n < 6 or n % 4 != 2:
        raise ValueError("matched panels must form a square of order at least six, 2 modulo 4")
    limit = index(max_repairs)
    if not 0 <= limit <= 3:
        raise ValueError("max_repairs must be between zero and three")
    groups = None if repair_groups is None else tuple(repair_groups)
    if groups is not None and len(groups) != n:
        raise ValueError("supply one repair group label per matched row")
    edges, impossible = _constraints(a, b)
    pending = deque([frozenset()])
    visited = set()
    while pending:
        deleted = pending.popleft()
        if deleted in visited:
            continue
        visited.add(deleted)
        phases, conflict = _phase_assignment(edges, impossible, deleted)
        if conflict:
            if len(deleted) < limit:
                if groups is not None and deleted:
                    group = groups[next(iter(deleted))]
                    conflict = [v for v in conflict if groups[v] == group]
                pending.extend(deleted | {v} for v in conflict)
            continue
        kept = tuple(sorted(phases))
        removed = tuple(sorted(deleted))
        new_right = [tuple((e + phases[i]) % 4 for e in b[i]) for i in kept]
        frame = [a[i] + row for i, row in zip(kept, new_right)]
        if not removed:
            return GluedPanels(tuple(frame), (), True)
        full = _recover_left(a, new_right, kept, removed)
        if full is None:
            finished = complete_quaternary_prefix(frame)
            if finished is None:
                raise ArithmeticError("a frame with at most three missing rows did not complete")
            full = [None] * n
            for i, row in zip(kept + removed, finished.tolist()):
                full[i] = tuple(map(int, row))
            full = tuple(full)
        return GluedPanels(full, removed, all(row[:len(a[0])] == a[i]
                                             for i, row in enumerate(full)))
    return None


def complete_quaternary_panel_group(left, partial_right, *, repair_columns=False):
    """Fill an entire missing group, with its left rows kept literally.

    Give an N-by-t fourth-root panel whose columns have Gram N I, and N
    right-hand rows, each None or a word of length N-t. The missing left
    rows must be linearly independent. The procedure is exact for this
    model. It selects the relative component phases by matching two tables
    of Gaussian residues, and returns the full exponent square or None.
    Each half has at most 4**ceil((c-1)/2) keys for c components.
    With repair_columns=True, also allow changes to the right columns,
    including the supplied entries. Try filling at most three nonflat columns
    at N = 2 modulo 4, or unitary rotations on disjoint pairs of columns
    when more than N/2 right-hand rows have already been supplied. A negative
    result with this option concerns these repairs. The left panel stays fixed.
    """
    left = _rows(left)
    n, t = len(left), len(left[0])
    partial = tuple(partial_right)
    w = n-t
    if w <= 0 or len(partial) != n:
        raise ValueError("supply N right-hand entries for an N-by-t panel with t < N")
    kept = [i for i, row in enumerate(partial) if row is not None]
    missing = [i for i, row in enumerate(partial) if row is None]
    if not kept or not missing:
        raise ValueError("supply at least one known and one missing right-hand row")
    known = tuple(_word(partial[i]) for i in kept)
    if any(len(row) != w for row in known):
        raise ValueError("each supplied right-hand row must have length N-t")
    columns = tuple(zip(*left))
    if any(_inner(columns[i], columns[j]) for i in range(t) for j in range(i)):
        raise ValueError("the left columns must be mutually orthogonal")
    edges, impossible = _constraints([left[i] for i in kept], known)
    left_missing = _literal([left[i] for i in missing])
    if len(missing) > t:
        raise ValueError("the missing left rows must be independent")
    orthogonal = all(not _inner(left[i], left[j]) for pos, i in enumerate(missing)
                     for j in missing[:pos])
    if not orthogonal:
        _, pivots = left_missing.rref()
        if len(pivots) != len(missing):
            raise ValueError("the missing left rows must be independent")
    phases, _ = _phase_assignment(edges, impossible, set())
    if phases is None:
        return None
    if orthogonal:
        denominator = Integer(t)
        left_factor = -left_missing * _literal([left[i] for i in kept]).H
    else:
        indices = list(pivots)
        coefficient = left_missing[:, indices].H
        denominator = coefficient.det(method="domain-ge").expand()
        adjugate = (denominator * coefficient.inv(method="DM")).applyfunc(lambda z: z.expand())
        known_columns = _literal([tuple(left[i][j] for j in indices) for i in kept])
        left_factor = -adjugate * known_columns.H
    components = []
    unseen = set(range(len(kept)))
    for start in range(len(kept)):
        if start not in unseen:
            continue
        unseen.remove(start)
        stack, group = [start], []
        while stack:
            j = stack.pop()
            group.append(j)
            for neighbor, _ in edges[j]:
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    stack.append(neighbor)
        components.append(group)

    oriented = _literal([tuple((e+phases[j]) % 4 for e in row) for j, row in enumerate(known)])
    # All components have the same denominator. Their Gaussian-integer
    # numerators depend linearly on the chosen component phases.
    contributions = [left_factor[:, group] * oriented[group, :] for group in components]
    encoded = {(denominator*z).expand(): e for e, z in enumerate(_UNITS)}
    if repair_columns:
        assignments = ((0, *free) for free in product(range(4), repeat=len(components)-1))
    else:
        selected = find_panel_component_phases(contributions, denominator)
        if selected is None:
            return None
        assignments = (selected,)
    for shifts in assignments:
        numerator = contributions[0].copy()
        for shift, block in zip(shifts[1:], contributions[1:]):
            numerator += _UNITS[shift] * block
        numerator = numerator.applyfunc(lambda z: z.expand())
        nonflat = {j for j in range(w) if any(numerator[i, j] not in encoded
                                              for i in range(len(missing)))}
        if nonflat and not repair_columns:
            raise ArithmeticError("the selected Gaussian congruences did not yield fourth roots")
        right = [None] * n
        for shift, group in zip(shifts, components):
            for j in group:
                i = kept[j]
                right[i] = tuple((e+phases[j]+shift) % 4 for e in known[j])
        if not nonflat:
            for i, row in zip(missing, numerator.tolist()):
                right[i] = tuple(encoded[z] for z in row)
            return tuple(a+b for a,b in zip(left, right))
        if n >= 6 and n % 4 == 2 and len(nonflat) <= 3:
            clean = tuple(j for j in range(w) if j not in nonflat)
            for i, row in zip(missing, numerator.tolist()):
                right[i] = tuple(encoded.get(z, 0) for z in row)
            retained = list(zip(*left)) + [tuple(row[j] for row in right) for j in clean]
            finished = complete_quaternary_prefix(retained)
            if finished is None:
                raise ArithmeticError("three-column completion failed")
            order = list(range(t)) + [t+j for j in clean] + [t+j for j in sorted(nonflat)]
            literal = finished.T.tolist()
            placement = sorted(range(n), key=order.__getitem__)
            return tuple(tuple(int(row[j]) for j in placement) for row in literal)
        if len(kept) > n//2:
            from .quaternary_column_pair_repair import repair_quaternary_column_pairs

            actual = [None] * n
            for i in kept:
                actual[i] = [_UNITS[e] for e in right[i]]
            for i, row in zip(missing, numerator.tolist()):
                actual[i] = [(z/denominator).expand(complex=True) for z in row]
            repaired = repair_quaternary_column_pairs(Matrix(actual), verify_gram=False)
            if repaired is not None:
                return tuple(a+b for a,b in zip(left, repaired))
    return None
