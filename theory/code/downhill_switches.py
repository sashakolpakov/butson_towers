"""Count every legal nonpositive two-switch on a regular Hadamard core."""

from itertools import combinations

from .signed_birkhoff_walk import CoreState, _column_defect


MAX_ORACLE_M = 64
MAX_CANDIDATE_VISITS = 5_000_000


def _defect_times_core(defect, rows):
    ones = [[j for j, entry in enumerate(row) if entry] for row in rows]
    product = []
    for defect_row in defect:
        out = [0] * len(rows)
        for k, weight in enumerate(defect_row):
            if weight:
                for j in ones[k]:
                    out[j] += weight
        product.append(out)
    return product


def _incident_rectangles(size, pairs, row_flags, column_flags, cell_flags):
    """Each rectangle belongs first to its row pair, column pair, or first cell."""
    seen_rows = [bytearray(size) for _ in range(size)]
    seen_columns = [bytearray(size) for _ in range(size)]
    seen_cells = [bytearray(size) for _ in range(size)]
    for a, b in row_flags:
        seen_rows[a][b] = 1
        for x, y in pairs:
            yield a, b, x, y

    for x, y in column_flags:
        seen_columns[x][y] = 1
        for a, b in pairs:
            if not seen_rows[a][b]:
                yield a, b, x, y

    for i, j in cell_flags:
        for k in range(size):
            if k == i:
                continue
            a, b = (i, k) if i < k else (k, i)
            if seen_rows[a][b]:
                continue
            for ell in range(size):
                if ell == j:
                    continue
                x, y = (j, ell) if j < ell else (ell, j)
                if seen_columns[x][y]:
                    continue
                if not (seen_cells[a][x] or seen_cells[a][y] or
                        seen_cells[b][x] or seen_cells[b][y]):
                    yield a, b, x, y
        seen_cells[i][j] = 1


def nonpositive_switches(state, *, max_candidate_visits=MAX_CANDIDATE_VISITS):
    """Return exact decreasing and neutral counts and one minimizing switch.

    The reported minimum is over legal switches with delta <= 0. Both
    minimum fields are None for an empty set. Ties use lexicographic order
    on (a,b,x,y) with a<b and x<y. The supplied CoreState is unchanged.
    The visit budget bounds the traversal before removing duplicate owners.
    """
    if not isinstance(state, CoreState):
        raise TypeError('a checked CoreState is required')
    if state.m > MAX_ORACLE_M:
        raise ValueError(f'cubic oracle budget requires m <= {MAX_ORACLE_M}')
    if (type(max_candidate_visits) is not int or
            not 0 <= max_candidate_visits <= MAX_CANDIDATE_VISITS):
        raise ValueError(f'visit budget must be an integer from 0 to {MAX_CANDIDATE_VISITS}')
    state.audit()
    v, lam = state.v, state.lam
    rows = state.rows()
    defect = state.defect
    column_defect = _column_defect(state)
    product = _defect_times_core(defect, rows)
    pairs = list(combinations(range(v), 2))

    # If all six magnitudes are < lambda/4, the two terms with
    # coefficient 2 and four with coefficient 1 cannot cancel 2*lambda.
    row_flags = [(a, b) for a, b in pairs if 4*abs(defect[a][b]) >= lam]
    column_flags = [(x, y) for x, y in pairs if 4*abs(column_defect[x][y]) >= lam]
    cell_flags = [(i, j) for i in range(v) for j in range(v)
                  if 4*abs(product[i][j]) >= lam]

    sparse_visits = ((len(row_flags) + len(column_flags)) * len(pairs)
                     + len(cell_flags) * (v-1)**2)
    dense_visits = len(pairs)**2
    visit_bound = min(sparse_visits, dense_visits)
    if visit_bound > max_candidate_visits:
        raise ValueError(f'candidate traversal needs a bound of {visit_bound} visits')
    if sparse_visits < dense_visits:
        mode = 'incident'
        candidates = _incident_rectangles(v, pairs, row_flags, column_flags, cell_flags)
    else:
        mode = 'all'
        candidates = ((a, b, x, y) for a, b in pairs for x, y in pairs)

    minimum_delta = minimum_switch = None
    decreasing = neutral = examined = 0
    for a, b, x, y in candidates:
        examined += 1
        ax, bx = rows[a][x], rows[b][x]
        orientation = ax - bx
        if not orientation or rows[a][y] != bx or rows[b][y] != ax:
            continue
        cross = product[a][y] - product[a][x] - product[b][y] + product[b][x]
        delta = 4*(2*lam + orientation*cross - 2*defect[a][b] - 2*column_defect[x][y])
        if delta > 0:
            continue
        if delta == 0:
            neutral += 1
        else:
            decreasing += 1
        switch = (a, b, x, y)
        if minimum_delta is None or (delta, switch) < (minimum_delta, minimum_switch):
            minimum_delta, minimum_switch = delta, switch

    if minimum_switch is not None and state.switch_delta(*minimum_switch) != minimum_delta:
        raise AssertionError('minimum switch disagrees with the direct energy increment')
    return dict(decreasing_count=decreasing, neutral_count=neutral,
                minimum_delta=minimum_delta, minimum_switch=minimum_switch,
                mode=mode, examined_rectangles=examined, candidate_visit_bound=visit_bound,
                flagged_row_pairs=len(row_flags), flagged_column_pairs=len(column_flags),
                flagged_cells=len(cell_flags))
