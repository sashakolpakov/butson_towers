"""Complete quaternary donors while preserving prescribed column entries or types."""

from collections import Counter
from itertools import combinations, permutations, product
from operator import index

from sympy import Matrix

from .quaternary_fiber_selection import _word
from .quaternary_panel_gluing import _UNITS, _literal
from .quaternary_tail_candidates import _inner, _prefix_rows


def complete_donor_from_column_types(donor, selected, actual_bank):
    """Extend prescribed orthogonal rows using the donor's projective column types.

    All entries are fourth-root exponents 0..3. Row i of actual_bank belongs
    at selected[i] in the returned full square. Each candidate column must
    equal a donor column on these rows up to a common fourth-root phase.
    Return None if a type is absent. Invalid donors, dimensions or
    orthogonality raise ValueError.

    With at least half the rows selected, every candidate meeting these
    conditions extends. Above half, permutation and phasing suffice.
    At exactly half a source column may also occur twice; the two copies
    receive opposite signs on the complementary rows.

    Below half, assign each occurrence to the next donor label of its type
    in cyclic input order. The algorithm tests exactly whether this assignment
    is a permutation or permits the same doubling operation after adding
    donor rows to reach half. A None result at this height concerns that
    assignment and construction. Worst-case work is O(w**3) at width w.
    """
    rows, width = _prefix_rows(donor, None, minimum_width=1)
    if len(rows) != width:
        raise ValueError("the donor must be square")
    try:
        labels = tuple(map(index, selected))
    except TypeError as exc:
        raise ValueError("selected row indices must be integers") from exc
    if len(set(labels)) != len(labels) or any(i < 0 or i >= width for i in labels):
        raise ValueError("selected row indices must be distinct and in range")
    bank, _ = _prefix_rows(actual_bank, width)
    if len(bank) != len(labels):
        raise ValueError("supply one candidate row per selected donor label")
    if not labels:
        return rows

    def pattern(column):
        return tuple((e-column[0]) % 4 for e in column)

    sources = {}
    for j, col in enumerate(zip(*(rows[i] for i in labels))):
        sources.setdefault(pattern(col), []).append(j)
    assigned, phases = [], []
    demands = Counter()
    for col in zip(*bank):
        p = pattern(col)
        if p not in sources:
            return None
        choices = sources[p]
        j = choices[demands[p] % len(choices)]
        demands[p] += 1
        assigned.append(j)
        phases.append((col[0]-rows[labels[0]][j]) % 4)

    multiplicity = Counter(assigned)
    upper = set(labels)
    if len(multiplicity) < width and 2*len(upper) < width:
        if max(multiplicity.values()) > 2:
            return None
        # An independent set of half the rows in the weighted Gram graph
        # exists exactly when each component admits the required two colors.
        changes = [(j, multiplicity[j]-1) for j in range(width) if multiplicity[j] != 1]
        neighbors = [[] for _ in rows]
        for i, k in combinations(range(width), 2):
            totals = [0]*4
            for j, change in changes:
                totals[(rows[i][j]-rows[k][j]) % 4] += change
            if totals[0] != totals[2] or totals[1] != totals[3]:
                neighbors[i].append(k)
                neighbors[k].append(i)
        colors = [-1]*width
        for start in range(width):
            if colors[start] != -1:
                continue
            colors[start] = 0
            component = [start]
            for i in component:
                for k in neighbors[i]:
                    if colors[k] == -1:
                        colors[k] = 1-colors[i]
                        component.append(k)
                    elif colors[k] == colors[i]:
                        return None
            fixed = {colors[i] for i in component if i in upper}
            if len(fixed) > 1:
                return None
            side = next(iter(fixed), 0)
            upper.update(i for i in component if colors[i] == side)

    seen = set()
    lower_phases = []
    for j, phase in zip(assigned, phases):
        lower_phases.append((phase + (2 if j in seen else 0)) % 4)
        seen.add(j)
    result = []
    for i, row in enumerate(rows):
        column_phases = phases if i in upper else lower_phases
        result.append(tuple((row[j]+p) % 4 for j,p in zip(assigned, column_phases)))
    return tuple(result)


def complete_donor_terminal_columns(donor, selected, prescribed, *, missing_columns=None):
    """Keep the donor's leading columns and prescribe its last d columns on selected rows.

    Supply a full square of fourth-root exponents 0..3, distinct zero-based
    row indices, and a word of length d for each selected index, in that order.
    Here 1 <= d <= 3. With no selected rows give missing_columns explicitly.
    Return a completed tuple of rows in the original order, or None exactly
    when no completion meets those prescriptions. Invalid inputs raise ValueError.

    Write S for the old suffix. Any new suffix is S times a unitary d-square,
    because its columns form a scaled orthonormal basis of the same complement.
    Thus proportional rows of S must change with the same relative phase.
    If the selected rows meet every projective row type of S, equality of
    the selected row Grams is sufficient: the isometry taking the selected
    old rows to the new ones extends unitarily and fixes all remaining images
    by proportionality. This covers every consistent one-column prescription.

    More generally, it suffices for the selected cubic row tensors x**(tensor 3)
    to span all the donor's cubic suffix tensors. For any column u of the
    unitary extension, (xu)**3 - conjugate(xu) is linear in that tensor:
    each old entry obeys conjugate(x_j) = x_j**3. Thus each image entry is
    zero or a fourth root. The squared row norm d forces every entry to
    be nonzero. At d=3 the symmetric cubic tensor has just ten coordinates.

    Otherwise d independent rows of S determine each possible new column.
    If the selected rows of S have rank r, there are at most 4**(d-r)
    pivot assignments per column. Exact interpolation checks flatness, then
    weighted inner products test mutual orthogonality in the physical donor.
    Only 4**(d-1) projective row types can occur. After checking the donor
    and grouping its rows, the search cost is bounded independently of width
    for fixed d.
    """
    rows, width = _prefix_rows(donor, None, minimum_width=1)
    if len(rows) != width:
        raise ValueError("the donor must be square")
    try:
        labels = tuple(map(index, selected))
        targets = tuple(_word(row) for row in prescribed)
        d = len(targets[0]) if missing_columns is None and targets else index(missing_columns)
    except TypeError as exc:
        raise ValueError("supply integer row labels and a suffix width") from exc
    if len(set(labels)) != len(labels) or any(i < 0 or i >= width for i in labels):
        raise ValueError("selected row indices must be distinct and in range")
    if not 1 <= d <= min(3, width):
        raise ValueError("the suffix width must be between one and three and fit the donor")
    if len(targets) != len(labels) or any(len(y) != d for y in targets):
        raise ValueError("supply one word of the specified suffix width per selected row")
    if not labels:
        return rows

    # Remove the phase of the first old suffix entry from both sides.
    # Every row in a projective class must then have the very same new word.
    offsets = tuple(row[-d] for row in rows)
    row_types = tuple(tuple((e-offset) % 4 for e in row[-d:])
                      for row, offset in zip(rows, offsets))
    constraints = {}
    for i, target in zip(labels, targets):
        pattern = row_types[i]
        word = tuple((e-offsets[i]) % 4 for e in target)
        if pattern in constraints and constraints[pattern] != word:
            return None
        constraints[pattern] = word
    if any(_inner(a, b) != _inner(constraints[a], constraints[b])
           for a, b in combinations(constraints, 2)):
        return None

    counts = Counter(row_types)
    replacements = None
    if len(counts) == len(constraints):
        replacements = constraints
    else:
        # One prescribed row fixes column phases for a given permutation.
        anchor = next(iter(constraints))
        for order in permutations(range(d)):
            phases = tuple((y-anchor[k]) % 4 for k,y in zip(order, constraints[anchor]))
            proposed = {p: tuple((p[k]+e) % 4 for k,e in zip(order, phases)) for p in counts}
            if all(proposed[p] == y for p,y in constraints.items()):
                replacements = proposed
                break

    if replacements is None:
        # At d=2 a nonmonomial unitary column (a,b) can have |a+rb|=1
        # only if Re(r*b*conj(a))=0. All donor ratios r must then be on
        # one antipodal pair. With only one of those types prescribed a
        # column phase always suffices; with both, the coverage test applied.
        if d == 2:
            return None

        # Give prescribed types priority for pivots. Only the remaining
        # independent rows need their output phases enumerated.
        patterns = tuple(constraints) + tuple(p for p in counts if p not in constraints)
        source = _literal(patterns)
        pivots = source.T.to_DM().rref()[1]
        interpolation = (source * source.extract(pivots, range(d)).inv()).applyfunc(
            lambda z: z.expand())
        pools = []
        for j in range(d):
            options = [(constraints[patterns[k]][j],) if patterns[k] in constraints
                       else range(4) for k in pivots]
            pool = []
            for trial in product(*options):
                column = (interpolation * Matrix([_UNITS[v] for v in trial])).applyfunc(
                    lambda z: z.expand())
                if all(value in _UNITS for value in column):
                    phases = tuple(_UNITS.index(value) for value in column)
                    if all(phases[k] == constraints[p][j]
                           for k, p in enumerate(constraints)):
                        pool.append(phases)
            if not pool:
                return None
            pools.append(pool)

        def perpendicular(a, b):
            sums = [0]*4
            for pattern, x, y in zip(patterns, a, b):
                sums[(x-y) % 4] += counts[pattern]
            return sums[0] == sums[2] and sums[1] == sums[3]

        for columns in product(*pools):
            if all(perpendicular(a, b) for a, b in combinations(columns, 2)):
                replacements = dict(zip(patterns, zip(*columns)))
                break
        else:
            return None

    return tuple(row[:-d] + tuple((e+offset) % 4 for e in replacements[p])
                 for row, p, offset in zip(rows, row_types, offsets))
