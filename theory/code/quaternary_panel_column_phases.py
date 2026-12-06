"""Generate two right banks of a balanced panel join by relative column phases."""

from dataclasses import dataclass
from itertools import combinations
from math import prod
from operator import index

from sympy import Matrix

from .quaternary_four_bank_transfer import FourBankTransfer, _check_tight, _transfer_donors
from .quaternary_panel_gluing import _UNITS, _literal, _rows
from .quaternary_prefix_completion import complete_quaternary_prefix
from .quaternary_tail_candidates import _prefix_rows


@dataclass(frozen=True)
class BankColumnJoin:
    """Counts over phase vectors on the first bank, with the second bank fixed."""

    coherent_assignments: int
    flat_assignments: int
    column_phases: tuple
    nonflat_columns: tuple
    square: tuple | None


def _expanded(matrix):
    return matrix.applyfunc(lambda z: z.expand())


def _phase_choices(u, v, target):
    """Return independent blocks of solutions of U diag(x) V* = target."""
    hu, hv = _expanded(u.H*u), _expanded(v.H*v)
    gram = _expanded(hu.multiply_elementwise(hv.T))
    rhs = _expanded(u.H*target*v).diagonal().T
    remaining = set(range(gram.rows))
    blocks = []
    for start in range(gram.rows):
        if start not in remaining:
            continue
        component = [start]
        remaining.remove(start)
        for j in component:
            for h in sorted(remaining):
                if gram[j,h] != 0:
                    component.append(h)
                    remaining.remove(h)
        cols = sorted(component)
        system = gram.extract(cols,cols).row_join(rhs.extract(cols,[0]))
        reduced, pivots = system.to_DM().rref()
        if len(cols) in pivots:
            return None
        reduced = reduced.to_Matrix()
        free = [j for j in range(len(cols)) if j not in pivots]
        if len(free) > 1:
            raise ArithmeticError("a balanced connected block had nullity greater than one")
        choices = []
        for trial in (_UNITS if free else (0,)):
            values = [trial]*len(cols)
            for row,j in enumerate(pivots):
                correction = reduced[row,free[0]]*trial if free else 0
                values[j] = (reduced[row,-1] - correction).expand()
            if all(z in _UNITS for z in values):
                choices.append(tuple(_UNITS.index(z) for z in values))
        if not choices:
            return None
        blocks.append((cols,choices))

    # The normal equations give a least-squares solution for every target.
    # Every solution has the same image, so one exact check suffices.
    phases = [0]*gram.rows
    for cols,choices in blocks:
        for j,e in zip(cols,choices[0]):
            phases[j] = e
    image = u*Matrix.diag(*(_UNITS[e] for e in phases))*v.H
    return blocks if _expanded(image - target).is_zero_matrix else None


def join_with_bank_column_phases(left, first_indices, first_bank, second_indices, second_bank,
                                 *, repair_columns=False):
    """Search all relative column phases of two right banks in polynomial time.

    The full left panel has N rows and t columns with column Gram N I.
    For balanced omission, supply matched ordered row indices for two
    nonempty right banks (phase exponents 0..3) whose heights sum to
    w=N-t. Their old left rows must be perpendicular within each bank.
    The t other left rows must be independent. The first right bank
    may rephase its columns independently. The second stays literal.

    Return None exactly if no such phases give orthogonal retained
    rows. Otherwise return counts of all coherent phase vectors and
    of those extending to full squares with both right banks kept in
    their selected gauges. The witness minimizes the number of nonflat
    columns of the forced right block; their indices and the phases use
    the original right column order. When none are nonflat, square is
    the full matrix in original row order. At N>=6, N=2 mod 4, setting
    repair_columns also fills up to three nonflat columns, retaining
    every left column and all other right columns.
    """
    return _join(left,first_indices,first_bank,second_indices,second_bank,repair_columns,())


def _join(left, first_indices, first_bank, second_indices, second_bank, repair_columns, templates):
    left = _rows(left)
    n, t = len(left), len(left[0])
    w = n-t
    first, second = tuple(map(index,first_indices)), tuple(map(index,second_indices))
    indices = first+second
    if (not first or not second or len(indices)!=w or len(set(indices))!=w
            or any(i<0 or i>=n for i in indices)):
        raise ValueError("two nonempty disjoint lists of matched row indices must total N-t")
    _check_tight(left,"left")
    u, _ = _prefix_rows(first_bank,w)
    v, _ = _prefix_rows(second_bank,w)
    if len(u)!=len(first) or len(v)!=len(second):
        raise ValueError("each right bank needs one matched left index per supplied row")
    for bank in (first,second):
        _prefix_rows((left[i] for i in bank),t)
    omitted = sorted(set(range(n))-set(indices))
    local_index = {row:j for j,row in enumerate(omitted)}
    local_templates = [([local_index[i] for i in ids],words) for ids,words in templates if ids]
    f = _literal([left[i] for i in omitted]).H
    if f.to_DM().rank()!=t:
        raise ValueError("the omitted left rows must be independent")

    a,b = _literal([left[i] for i in first]), _literal([left[i] for i in second])
    u_matrix, v_matrix = _literal(u), _literal(v)
    blocks = _phase_choices(u_matrix,v_matrix,_expanded(-a*b.H))
    if blocks is None:
        return None
    inv = -f.inv(method="DM")
    contribution = _expanded(inv*a.H*u_matrix)
    fixed = _expanded(inv*b.H*v_matrix)
    # Forced column j depends only on its own input phase, even before
    # a full assignment is chosen. A missing word marks a nonflat column.
    forced = []
    for j in range(w):
        entries = []
        for root in _UNITS:
            col = _expanded(fixed[:,j]+root*contribution[:,j])
            encoded = tuple(_UNITS.index(z) for z in col) if all(z in _UNITS for z in col) else None
            if encoded is not None:
                for ids,words in local_templates:
                    if len({(encoded[i]-row[j]) % 4 for i,row in zip(ids,words)}) != 1:
                        encoded = None
                        break
            entries.append(encoded)
        forced.append(entries)
    phases = [0]*w
    flat_count = 1
    for cols,choices in blocks:
        costs = [sum(forced[j][e] is None for j,e in zip(cols,option)) for option in choices]
        flat_count *= costs.count(0)
        best = choices[costs.index(min(costs))]
        for j,e in zip(cols,best):
            phases[j] = e
    bad = tuple(j for j,e in enumerate(phases) if forced[j][e] is None)
    total = prod(len(options) for _,options in blocks)
    square = None
    if not bad or (repair_columns and n>=6 and n%4==2 and len(bad)<=3):
        columns = list(zip(*left))
        clean = [j for j in range(w) if j not in bad]
        for j in clean:
            col = [0]*n
            for i,row in zip(first,u):
                col[i] = (row[j]+phases[j]) % 4
            for i,row in zip(second,v):
                col[i] = row[j]
            for i,e in zip(omitted,forced[j][phases[j]]):
                col[i] = e
            columns.append(tuple(col))
        if bad:
            completed = complete_quaternary_prefix(columns)
            if completed is None:
                raise ArithmeticError("the certified terminal columns did not complete")
            tail = completed.tolist()[len(columns):]
            for j,col in sorted(zip(bad,tail)):
                columns.insert(t+j,col)
        square = tuple(tuple(map(int,row)) for row in zip(*columns))
    return BankColumnJoin(total,flat_count,tuple(phases),bad,square)


@dataclass(frozen=True)
class PhasedFourBankTransfer(FourBankTransfer):
    """A repeatable transfer with the selected common gauge on each right bank."""

    relative_phase_count: int
    donor_column_phases: tuple


def transfer_with_bank_column_phases(old_donors, old_selected, new_donors, new_selected):
    """Decide a full four-bank step over all independent relative column phases.

    Inputs and slot order agree with four_bank_transfer. Row correspondences
    and row phases are fixed. Each of the four proposed new donors may use
    an arbitrary fourth-root phase on each column. One nonempty donor's
    column phases are set to zero by the global right column gauge. The
    count distinguishes resulting right panels in this gauge; unused donor
    rows add no multiplicity. None excludes every such relative assignment.
    A successful result supplies the full new donors for a subsequent step.
    """
    old, unused, new, proposed, t = _transfer_donors(
        old_donors, old_selected, new_donors, new_selected)
    w = t+2
    # Some pair of banks has total height t. Its unused left restrictions
    # are independent by the scalar sum of the old four donor projections.
    blank = next((pair for pair in combinations(range(4),2)
                  if sum(len(unused[g]) for g in pair)==t),None)
    if blank is None:
        raise ArithmeticError("no saturated pair occurred in a verified old panel")
    first,second = [g for g in range(4) if g not in blank]
    left = [old[g][j] for g in range(4) for j in unused[g]]
    positions = []
    start = 0
    for ids in unused:
        positions.append(tuple(range(start,start+len(ids))))
        start += len(ids)
    banks = [[new[g][i] for i in proposed[g]] for g in range(4)]
    templates = [(positions[g],banks[g]) for g in blank]
    joined = _join(left,positions[first],banks[first],positions[second],banks[second],
                   False,templates)
    if joined is None or joined.square is None:
        return None
    gauges = []
    for ids,bank in zip(positions,banks):
        if ids:
            actual = joined.square[ids[0]][t:]
            gauges.append(tuple((a-b) % 4 for a,b in zip(actual,bank[0])))
        else:
            gauges.append((0,)*w)
    updated = tuple(tuple(tuple((a+b) % 4 for a,b in zip(row,gauge)) for row in donor)
                    for donor,gauge in zip(new,gauges))
    return PhasedFourBankTransfer(joined.square,old,unused,updated,proposed,(),
                                  joined.flat_assignments,tuple(gauges))
