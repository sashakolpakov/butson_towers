"""Exact fourth-root repair by unitary changes on disjoint pairs of columns."""

from collections import defaultdict

from sympy import I, Matrix, MatrixBase, eye

from .quaternary_two_banks import _bipartite_mates


_EXPONENT = {1: 0, I: 1, -1: 2, -I: 3}
_DEFECT = {**dict.fromkeys(_EXPONENT, 0), 0: -1,
           **{a+b*I: 1 for a in (-1, 1) for b in (-1, 1)}}


def _pair_axis(left, right):
    axes = {(_EXPONENT[y] - _EXPONENT[x]) % 2 for x, y in zip(left, right)
            if x in _EXPONENT and y in _EXPONENT}
    return next(iter(axes)) if len(axes) == 1 else None


def repair_quaternary_column_pairs(panel, *, verify_gram=True):
    """Return fourth-root exponent rows, or None if no disjoint pair repair exists.

    Give a nonempty exact Gaussian-rational SymPy matrix B with B* B = N I,
    where N is its row count. More than half its rows must consist of
    literal fourth roots. A repair may apply an arbitrary unitary on each
    selected pair of columns, including their entries on these known rows.
    The row Gram is preserved. Set verify_gram=False only when the caller
    already established the column Gram.
    """
    if not isinstance(panel, MatrixBase) or not 0 < panel.cols <= panel.rows:
        raise ValueError("expected a nonempty SymPy matrix with at most as many columns as rows")
    entries = []
    for z in panel:
        a, b = z.as_real_imag()
        if not a.is_Rational or not b.is_Rational:
            raise ValueError("panel entries must be exact Gaussian rationals")
        entries.append(a+b*I)
    panel = Matrix(panel.rows, panel.cols, entries)
    n, w = panel.shape
    if verify_gram:
        gram = (panel.H*panel).applyfunc(lambda z: z.expand())
        if gram != n*eye(w):
            raise ValueError("panel columns must have Gram N I")
    if 2*sum(all(z in _EXPONENT for z in row) for row in panel.tolist()) <= n:
        raise ValueError("strictly more than half of the panel rows must be flat")
    if any(z not in _DEFECT for z in entries):
        return None

    columns = [tuple(panel.col(j)) for j in range(w)]
    groups = defaultdict(list)
    for j, column in enumerate(columns):
        defects = tuple(_DEFECT[z] for z in column)
        if any(defects):
            groups[defects].append(j)

    # On the majority rows, orthogonality forces at least two column ratios.
    # Adjacent ratios determine a monomial transform. Opposite ratios leave
    # a quarter turn of the difference vector (1,-1), fixing (1,1).
    alpha, beta = (1+I)/2, (1-I)/2
    for defects, left in groups.items():
        opposite = tuple(-x for x in defects)
        right = groups.get(opposite, ())
        if len(left) != len(right):
            return None
        if defects > opposite:
            continue
        axes = [[_pair_axis(columns[j], columns[k]) for k in right] for j in left]
        neighbors = [[i for i, axis in enumerate(row) if axis is not None] for row in axes]
        mates, _ = _bipartite_mates(neighbors, len(right))
        if -1 in mates:
            return None
        for i, mate in enumerate(mates):
            j, k = left[i], right[mate]
            phase = (-I)**axes[i][mate]
            x, y = columns[j], [phase*z for z in columns[k]]
            columns[j] = tuple((alpha*a+beta*b).expand() for a,b in zip(x,y))
            columns[k] = tuple((beta*a+alpha*b).expand() for a,b in zip(x,y))

    return tuple(tuple(_EXPONENT[z] for z in row) for row in zip(*columns))
