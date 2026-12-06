"""Exact fourth-root bases for low-rank components of a column Gram matrix."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product

import numpy as np
from sympy import Float, I, Matrix, ZZ_I

from search.code.paley_sextic_operator import rank_mod_prime
from .quaternary_fiber_selection import _word
from .quaternary_panel_gluing import _UNITS
from .quaternary_tail_candidates import _inner, _prefix_rows


@lru_cache(maxsize=1)
def _ratio_lines():
    """The complex affine lines through pairs on the 4-by-4 root grid."""
    roots = tuple(ZZ_I(x, y) for x, y in ((1,0), (0,1), (-1,0), (0,-1)))
    grid = tuple(product(roots, repeat=2))
    lines = set()
    for (a,b), (c,d) in combinations(grid, 2):
        mask = sum(1 << j for j, (u,v) in enumerate(grid)
                   if (u-a)*(d-b) == (v-b)*(c-a))
        lines.add(mask)
    return tuple(lines)


def one_third_splits(columns):
    """Find a joint ratio class of size N/3 isolatable in a rank-three span.

    Each returned tuple C has N/3 indices. The span contains the first
    column restricted to C and zero elsewhere. Changing this column's
    phase on C therefore stays flat and in the span. All three input
    columns must be fourth-root exponent words of equal positive length.
    Dependent triples have no rank-three split and return an empty tuple.
    """
    words = tuple(_word(col) for col in columns)
    if len(words) != 3 or not words[0] or len({len(col) for col in words}) != 1:
        raise ValueError("supply three fourth-root columns of the same positive length")
    n = len(words[0])
    if n % 3:
        return ()
    types = tuple(4*((b-a) % 4) + (c-a) % 4 for a,b,c in zip(*words))
    counts = Counter(types)
    support = sum(1 << j for j in counts)
    splits = []
    for j, count in counts.items():
        if 3*count != n or len(counts) < 3:
            continue
        outside = support ^ (1 << j)
        if any(not (line & (1 << j)) and (outside & line) == outside for line in _ratio_lines()):
            splits.append(tuple(i for i, t in enumerate(types) if t == j))
    return tuple(splits)


def find_exceptional_third(columns):
    """Find a possible separate class of an exceptional rank-three resolution.

    Return three catalogue indices and a tuple of physical indices, or None.
    Absence excludes both class types. A returned split alone does not
    certify positive weights or orthogonality to another component.
    """
    words = tuple(_word(col) for col in columns)
    if not words:
        return None
    n = len(words[0])
    if not n or any(len(col) != n for col in words):
        raise ValueError("supply fourth-root columns of the same positive length")
    if n % 3:
        return None
    h = n // 3
    neighbors = [set() for _ in words]
    for j, col in enumerate(words):
        for i in range(j):
            z = _inner(col, words[i])
            if z.x % h or z.y % h:
                continue
            if (z.x//h)**2 + (z.y//h)**2 in (1, 5):
                neighbors[i].add(j)
    for i, later in enumerate(neighbors):
        for j in sorted(later):
            for k in sorted(later & neighbors[j]):
                splits = one_third_splits((words[i], words[j], words[k]))
                if splits:
                    return (i, j, k), splits[0]
    return None


def exceptional_component_bound(prefix):
    """Bound the number of exceptional rank-three components from a fixed prefix.

    Supply nonempty perpendicular fourth-root exponent rows at N = 2 mod 4.
    If their complement admits a positive resolution on distinct flat lines
    whose nonorthogonality components all have rank at most three, any
    nonintegral part consists of an even number of exceptional components,
    at least four and at most the returned bound. Zero certifies integrality
    under the stated hypothesis. This does not test existence of a resolution.
    """
    rows, n = _prefix_rows(prefix, None, 2)
    if not rows or n % 4 != 2:
        raise ValueError("supply a nonempty orthogonal prefix at width 2 modulo 4")
    missing = n - len(rows)
    if n % 3 or missing < 12:
        return 0
    # The columns of F are the supplied words.  Realify F F* over F_9
    # before finding its rank over F_3.  Each native product is an integer
    # sum of at most N fourth roots.
    exponents = np.array(rows, dtype=np.int8).T
    real = np.array((1, 0, -1, 0), dtype=np.int64)[exponents]
    imag = np.array((0, 1, 0, -1), dtype=np.int64)[exponents]
    gram_real = (real @ real.T + imag @ imag.T) % 3
    gram_imag = (imag @ real.T - real @ imag.T) % 3
    realified = np.block([[gram_real, -gram_imag], [gram_imag, gram_real]])
    rank = rank_mod_prime(realified, 3) // 2
    cap = (missing - rank) // 3
    cap -= cap % 2
    return cap if cap >= 4 else 0


def complete_small_flat_component(gram, *, flat_column=None):
    """Return orthogonal exponent columns with outer-product sum equal to gram.

    Supply an exact Hermitian N-by-N matrix K=N times a projection of rank
    r=1,2,3, with constant diagonal r, using exact SymPy-compatible entries.
    At r=3 supply one known fourth-root column of its range as exponents 0..3.
    A supplied column is kept literally at every rank. With a valid projection
    and eligible supplied column, None certifies that no fourth-root basis
    exists in its range. Input and output use column outer products y y*.
    """
    k = Matrix(gram)
    n = k.rows
    if not n or k.cols != n or any(e.has(Float) for e in k):
        raise ValueError("supply an exact, nonempty, square Gram matrix")
    rank = k[0, 0]
    if rank not in (1, 2, 3) or any(k[i,i] != rank for i in range(n)):
        raise ValueError("the Gram must have constant diagonal one, two or three")
    if k != k.H:
        raise ValueError("the Gram must be Hermitian")
    if rank == 3 and flat_column is None:
        raise ValueError("rank three requires one eligible flat column")

    columns = []
    residual = k
    if flat_column is not None:
        word = _word(flat_column)
        if len(word) != n:
            raise ValueError("the supplied flat column must have the full physical height")
        y = Matrix([_UNITS[e] for e in word])
        if any(v.expand() != 0 for v in k*y-n*y):
            raise ValueError("the supplied flat column must belong to the projection's range")
        columns.append(word)
        residual = k-y*y.H

    remaining = rank-len(columns)
    if remaining == 1:
        v = residual[:,0]
        if any(z not in _UNITS for z in v):
            return None
        columns.append(tuple(_UNITS.index(z) for z in v))
    elif remaining == 2:
        same = {0, 2, -2, 2*I, -2*I}
        cross = {1+I, 1-I, -1+I, -1-I}
        colors = [residual[0,j] not in same for j in range(n)]
        for j in range(n):
            for h in range(j+1):
                allowed = cross if colors[j] != colors[h] else same
                if residual[j,h] not in allowed:
                    return None
        q = next((j for j in range(n) if not colors[j] and residual[0,j] == 0), None)
        if q is None:
            return None
        a, b = residual[:,0], residual[:,q]
        j = next((j for j in range(n) if colors[j]), None)
        eta = 1 if j is None else (I*a[j]/b[j]).expand()
        for sign in (1, -1):
            v = [((x+sign*eta*y)/2).expand() for x,y in zip(a,b)]
            if any(z not in _UNITS for z in v):
                return None
            columns.append(tuple(_UNITS.index(z) for z in v))

    # This also verifies the scale and projection hypotheses without
    # multiplying two dense physical Gram matrices.
    if any(_inner(a,b) for a,b in combinations(columns,2)):
        return None
    for i in range(n):
        for j in range(i+1):
            if sum(_UNITS[(v[i]-v[j]) % 4] for v in columns) != k[i,j]:
                return None
    return tuple(columns)
