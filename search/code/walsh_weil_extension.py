"""Replay index-eight certificates and expand doubled Walsh charts of index eight or sixteen."""

import argparse
import hashlib
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np

from search.code.extension_phase_gauss_sections import PolynomialField
from search.code.find_walsh_weil_sections import (
    Chart, INFINITY, compatible_charts, pair_orders, representative,
)


DATA = Path(__file__).resolve().parents[1] / 'data/walsh-weil-extensions.json'
# Coefficients are constant first. PolynomialField checks irreducibility.
FIELDS = {
    9: (3, [1, 0, 1]), 25: (5, [3, 0, 1]), 27: (3, [1, 2, 0, 1]),
    49: (7, [1, 0, 1]), 81: (3, [1, 0, 1, 1, 1]),
    121: (11, [1, 0, 1]), 125: (5, [1, 0, 1, 1]),
}


def nonsquare_mate(field, chart, nonsquare):
    """Transform all lines by z -> nonsquare*z and keep the cross signs."""
    def image(x):
        return INFINITY if x == INFINITY else int(field.product[nonsquare, x])

    # The map negates every determinant character. The image representative
    # at infinity must additionally be rescaled from (nonsquare, 0) to (1, 0).
    return Chart(
        tuple(map(image, chart.rows)),
        tuple(map(image, chart.columns)),
        tuple(-s if r == INFINITY else s for r, s in zip(chart.rows, chart.row_signs)),
        tuple(s if c == INFINITY else -s for c, s in zip(chart.columns, chart.column_signs)),
    )


def orientation_charts(field, squares):
    """Collect orientations from normalized charts and their nonsquare projective images."""
    q = field.q
    # Infinity is the last index, also accessible by the index -1.
    chi = np.where(np.isin(np.arange(q), tuple(squares)), 1, -1)
    chi[0] = 0
    signs = np.zeros((q+1, q+1), dtype=np.int8)
    signs[:q, :q] = chi[field.difference]
    signs[INFINITY, :q] = 1
    signs[:q, INFINITY] = chi[field.difference[0, 1]]

    def representatives(columns):
        # Columns with the same three signs give the same cross signs. For
        # the two-column determinant, only its quadratic character matters.
        choices = {}
        for c, d in combinations(columns, 2):
            for u, v in ((c, d), (d, c)):
                choices.setdefault(int(signs[u, v]), (u, v))
            if len(choices) == 2:
                break
        return tuple(choices.values())

    catalogue = {}
    for fourth in range(2, q):
        rows = (INFINITY, 0, 1, fourth)
        groups = {}
        for c in range(2, q):
            if c != fourth:
                signature = tuple(int(signs[r, c]) for r in rows[1:])
                groups.setdefault(signature, []).append(c)
        pairs = {s: representatives(cols) for s, cols in groups.items()}
        for (e, f, g), first in pairs.items():
            second = pairs.get((e, -f, -g), ())
            for ab in first:
                for cd in second:
                    cc = ab + cd
                    for rr in pair_orders(rows):
                        cs = tuple(int(signs[rr[0], c]) for c in cc)
                        rs = tuple(int(signs[r, cc[0]])*cs[0] for r in rr)
                        signature = tuple(int(signs[pts[j], pts[j+1]])*ss[j]*ss[j+1]
                                          for pts, ss in ((rr, rs), (cc, cs)) for j in (0, 2))
                        catalogue.setdefault(signature, Chart(rr, cc, rs, cs))
                        if len(catalogue) == 16:
                            return catalogue

    nonsquare = next(x for x in range(1, q) if x not in squares)
    for signature, chart in tuple(catalogue.items()):
        opposite = tuple(-s for s in signature)
        if opposite not in catalogue:
            catalogue[opposite] = nonsquare_mate(field, chart, nonsquare)
    return catalogue


def compile_stages(field, squares, row_orientations, column_orientations, charts, middle_width=2):
    """Compile four field-gate layers for Walsh stages of sizes 2, middle_width, 2."""
    if middle_width not in (2, 4):
        raise ValueError('the middle Walsh stage must have width two or four')
    mul, sub, inv = field.product, field.difference, field.inverse
    nonsquare = next(t for t in range(1, field.q) if t not in squares)

    def scale(sign):
        return 1 if sign == 1 else nonsquare

    def oriented_pair(points, signs, target):
        u, v = [tuple(mul[scale(sign), z] for z in representative(point))
                for point, sign in zip(points, signs)]
        det = sub[mul[u[0], v[1]], mul[u[1], v[0]]]
        if det == 0:
            raise ArithmeticError('coincident directions')
        correction = mul[target, inv[det]]
        if correction not in squares:
            raise ArithmeticError('incompatible pair orientations')
        return u, tuple(mul[correction, z] for z in v)

    left, middle_left, middle_right, right = {}, {}, {}, {}
    for (a, t), chart in charts.items():
        for b in range(middle_width):
            k = scale(row_orientations[middle_width*a+b])
            n = inv[k]
            j = 2*b
            rsigns = (chart.row_signs[j], (-1)**t * chart.row_signs[j+1])
            (x, y), (z, w) = oriented_pair(chart.rows[j:j+2], rsigns, k)
            middle_left[a,b,t] = [[sub[0,y], x], [sub[0,mul[w,n]], mul[z,n]]]
            left[a,b,0] = [[1,0],[0,1]]
            left[a,b,1] = [[0,k],[sub[0,n],0]]
        for s in range(middle_width):
            k = scale(column_orientations[2*s+t])
            n = inv[k]
            j = 2*s
            csigns = (chart.column_signs[j], (-1)**a * chart.column_signs[j+1])
            (x, y), (z, w) = oriented_pair(chart.columns[j:j+2], csigns, k)
            middle_right[a,s,t] = [[x, mul[z,n]], [y, mul[w,n]]]
            right[0,s,t] = [[0,1],[sub[0,1],0]]
            right[1,s,t] = [[n,0],[0,k]]
    coordinates = tuple(product(range(2), range(middle_width), range(2)))
    return np.array([[layer[key] for key in coordinates] for layer in
                     (left, middle_left, middle_right, right)], dtype=int).tolist()


def compile_chart(field, rows, columns, gauge):
    """Compile a bridge record (finite rows, columns, gauge) into four gate layers.

    Infinity precedes the supplied finite rows. Bit j of gauge is the sign
    bit for finite row j. Consecutive rows and columns form the doubled pairs.
    Pass the returned layers to exponent_matrix with middle_width=len(columns)//2.
    """
    rows = (INFINITY, *rows)
    columns = tuple(columns)
    width = len(columns)//2
    if width not in (2,4) or len(rows) != 2*width or len(columns) != 2*width:
        raise ValueError('expected a doubled Walsh chart of width two or four')
    finite_points = rows[1:] + columns
    if len(set(finite_points)) != len(finite_points) or any(x not in range(field.q) for x in finite_points):
        raise ValueError('chart directions must be distinct finite field elements')
    if not 0 <= gauge < 1 << (len(rows)-1):
        raise ValueError('row gauge exceeds the number of finite directions')
    squares = set(field.product.diagonal()[1:])
    nonsquare = next(x for x in range(1, field.q) if x not in squares)
    row_signs = (1, *(1-2*((gauge >> j)&1) for j in range(len(rows)-1)))
    chart = Chart(rows, columns, row_signs, (1,)*len(columns))

    def character(u,v):
        if u == INFINITY:
            return 1
        return 1 if field.difference[u,v] in squares else -1

    for i,row in enumerate(rows):
        for j,column in enumerate(columns):
            sign = (-1)**((i//2 & j//2).bit_count())
            if row_signs[i]*character(row,column) != sign:
                raise ValueError(f'doubled Walsh sign mismatch at {(i,j)}')
    row_pairs = tuple(row_signs[j]*row_signs[j+1]*character(rows[j],rows[j+1])
                      for j in range(0,len(rows),2))
    column_pairs = tuple(character(columns[j],columns[j+1]) for j in range(0,len(columns),2))
    mate = nonsquare_mate(field, chart, nonsquare)
    charts = {(a,t): chart if a == t else mate for a,t in product(range(2),repeat=2)}
    row_orientations = [(-1)**a * u for a in range(2) for u in row_pairs]
    column_orientations = [(-1)**t * v for v in column_pairs for t in range(2)]
    return compile_stages(field, squares, row_orientations, column_orientations, charts, width)


def exponent_matrix(field, layers, middle_width=2):
    """Expand the untraced array of order 4*middle_width*q.

    The output occupies (4*middle_width*q)**2 labels. Each label uses the
    smallest unsigned integer dtype that holds q-1. PolynomialField itself
    stores dense field arithmetic tables of size q by q.
    """
    if middle_width not in (2,4):
        raise ValueError('the middle Walsh stage must have width two or four')
    outer = 4*middle_width
    q = field.q
    mul, sub = field.product, field.difference
    add = sub[:, sub[0]]
    g = np.asarray(layers)
    if (g.shape != (4,outer,2,2) or not np.issubdtype(g.dtype, np.integer)
            or np.any(g < 0) or np.any(g >= q)):
        raise ValueError(f'four layers of {outer} 2-by-2 field matrices are required')
    if np.any(sub[mul[g[:,:,0,0],g[:,:,1,1]], mul[g[:,:,0,1],g[:,:,1,0]]] != 1):
        raise ValueError('stage outside SL(2,q)')

    def matrix_product(left, right):
        return add[mul[left[:,0,None],right[None,0,:]], mul[left[:,1,None],right[None,1,:]]]

    sq = mul.diagonal()
    squares = set(sq[1:])
    twice_xy = mul[2, mul]
    result = np.empty((outer*q,outer*q), dtype=np.min_scalar_type(q-1))
    coordinates = tuple(product(range(2), range(middle_width), range(2)))
    for i, (a,b,c) in enumerate(coordinates):
        for j, (r,s,t) in enumerate(coordinates):
            h = matrix_product(g[0,i], g[1,2*(middle_width*a+b)+t])
            h = matrix_product(h, g[2,2*(middle_width*a+s)+t])
            (alpha,beta), (_,delta) = matrix_product(h,g[3,j])
            if beta == 0 or (beta in squares) != ((a*r+(b&s).bit_count()+c*t)%2 == 0):
                raise ValueError(f'Walsh sign mismatch at {(i,j)}')
            numerator = add[sub[mul[delta,sq][:,None],twice_xy], mul[alpha,sq][None,:]]
            result[i*q:(i+1)*q,j*q:(j+1)*q] = mul[field.inverse[mul[2,beta]],numerator]
    return result


def check_row_differences(field, labels, multiplicity=8):
    """Check every unordered row pair without relying on the Weil argument."""
    n, q = len(labels), field.q
    if labels.shape != (multiplicity*q, multiplicity*q):
        raise ValueError('matrix dimensions do not match the requested multiplicity')
    # Each earlier row gets a separate interval of q bins in each histogram.
    offsets = (q*np.arange(n))[:,None]
    for j in range(1,n):
        differences = field.difference[labels[:j],labels[j]]
        counts = np.bincount((offsets[:j] + differences).ravel(), minlength=j*q)
        if np.any(counts != multiplicity):
            raise ValueError(f'row {j} has an unbalanced difference with an earlier row')
    return n*(n-1)//2


def search_record(q):
    p, modulus = FIELDS[q]
    field = PolynomialField(p, modulus)
    squares = set(field.product.diagonal()[1:])
    catalogue = orientation_charts(field, squares)
    choice = compatible_charts(catalogue)
    record = {'q':q, 'p':p, 'modulus':modulus, 'orientation_signatures':len(catalogue)}
    if choice is None:
        return dict(record, status='no compatible chart')
    stages = compile_stages(field, squares, *choice)
    labels = exponent_matrix(field, stages)
    return dict(record, status='verified', stages=stages,
                labels_sha256=hashlib.sha256(labels.tobytes()).hexdigest(),
                exact_row_pairs=check_row_differences(field, labels))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--field-order', type=int, choices=tuple(FIELDS))
    parser.add_argument('--search', action='store_true', help='regenerate certificates for the selected fields as JSON')
    args = parser.parse_args()
    orders = (args.field_order,) if args.field_order else FIELDS
    if args.search:
        print(json.dumps({'format':1, 'records':[search_record(q) for q in orders]},separators=(',',':')))
        return
    records = {r['q']:r for r in json.loads(DATA.read_text())['records']}
    for q in orders:
        record = records[q]
        if record['status'] != 'verified':
            if search_record(q) != record:
                raise ValueError('negative chart search did not replay')
            print(f'q={q}: no compatible chart')
            continue
        p, modulus = FIELDS[q]
        if (record['p'], record['modulus']) != (p, modulus):
            raise ValueError('certificate field differs from the selected field')
        field = PolynomialField(p, modulus)
        labels = exponent_matrix(field, record['stages'])
        pairs = check_row_differences(field, labels)
        if pairs != record['exact_row_pairs'] or hashlib.sha256(labels.tobytes()).hexdigest() != record['labels_sha256']:
            raise ValueError('certificate digest or row-pair count differs')
        print(f'GH({8*q},EA({q})): all {pairs:,} pairs contain each field difference eight times')


if __name__ == '__main__':
    main()
