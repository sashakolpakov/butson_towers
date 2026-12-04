"""Literal periodic-correlation witnesses for real 128-modular Goethals–Seidel arrays."""

import argparse
import json
from math import gcd

# The first integer selects the subgroup of powers in (Z/m)^*. Each of
# the following four bitmasks selects the negative orbits of one sequence.
WITNESSES = {
    2396: (2, (0, 2, 0, 6)),
    2676: (2, (60, 198, 128, 148)),
    3004: (10, (94, 1018, 118, 1012)),
    4460: (4, (2, 10580, 30, 6150)),
    4676: (2, (56, 152, 128, 140)),
    5308: (2, (2, 6, 6, 6)),
    5468: (2, (0, 2, 0, 6)),
    5692: (6, (4, 94, 30, 62)),
    5748: (2, (54, 166, 128, 146)),
    5884: (10, (10, 322, 26, 244)),
    6332: (2, (2, 6, 6, 6)),
    6852: (2, (0, 20, 2, 20)),
    6988: (6, (22, 30, 24, 28)),
}


def negative_positions(m, exponent, masks):
    units = {pow(x, exponent, m) for x in range(1,m) if gcd(x,m) == 1}
    remaining = set(range(m))
    orbits = []
    while remaining:
        x = min(remaining)
        orbit = {(u*x) % m for u in units}
        orbits.append(sum(1 << j for j in orbit))
        remaining.difference_update(orbit)
    if len(masks) != 4 or any(mask < 0 or mask >> len(orbits) for mask in masks):
        raise ValueError("expected four valid orbit masks")
    return tuple(sum(orbit for i, orbit in enumerate(orbits) if mask >> i & 1) for mask in masks)


def correlations(m, sequences):
    """All integer periodic autocorrelation sums, including the diagonal."""
    full = (1 << m)-1
    if len(sequences) != 4 or any(bits < 0 or bits > full for bits in sequences):
        raise ValueError("invalid packed binary quadruple")
    result = []
    for s in range(m):
        total = 0
        for bits in sequences:
            shifted = ((bits << s) & full) | (bits >> (m-s))
            total += m - 2*(bits ^ shifted).bit_count()
        result.append(total)
    return result


# Each entry gives (sequence, transpose, reversal, sign). Reversal is
# the column permutation y -> -y; a circulant C_i has C_i[x,y]=s_i[y-x].
BLOCKS = (
    ((0,0,0,1), (1,0,1,1), (2,0,1,1), (3,0,1,1)),
    ((1,0,1,-1), (0,0,0,1), (3,1,1,-1), (2,1,1,1)),
    ((2,0,1,-1), (3,1,1,1), (0,0,0,1), (1,1,1,-1)),
    ((3,0,1,-1), (2,1,1,-1), (1,1,1,1), (0,0,0,1)),
)


def sign_entry(m, sequences, i, j):
    if not (0 <= i < 4*m and 0 <= j < 4*m):
        raise ValueError("coordinate outside the stated order")
    a, x = divmod(i,m)
    b, y = divmod(j,m)
    index, transposed, reversed_columns, sign = BLOCKS[a][b]
    y = -y if reversed_columns else y
    s = x-y if transposed else y-x
    return -sign if (sequences[index] >> (s % m)) & 1 else sign


def verify(order):
    m = order//4
    exponent, masks = WITNESSES[order]
    seq = negative_positions(m, exponent, masks)
    gram = correlations(m, seq)
    if gram[0] != order or any(x % 128 for x in gram[1:]):
        raise ValueError(f"periodic 128-modular Gram failed at order {order}")
    return dict(order=order, sequence_length=m, checked_displacements=m,
                largest_ordinary_correlation=max(map(abs,gram[1:])))


# A channel is a symmetric normalized Hadamard core C, all ones J, or
# D=J−2I. The site multiplicities sum to the order divided by four.
SITE_WITNESSES = {
    (2876, 64): (((19, 16), (83, 5)), ("-C", "-C", "-J", "C")),
    (3452, 128): (((39, 5), (167, 4)), ("-C", "-C", "-C", "-D")),
    (4348, 128): (((115, 4), (627, 1)), ("-D", "D", "-J", "-C")),
    (6476, 128): (((71, 20), (199, 1)), ("C", "-J", "D", "-J")),
}


def _propus(order):
    """Di Matteo, Đoković and Kotsireas, arXiv:1503.04226, §4.2 first solution."""
    from .dyadic_modular_orders import normalized

    if order == 116:
        A = {0,4,5,6,7,9,13,16,20,22,23,24,25}
        D = {0,1,2,3,5,8,10,13,14,15,18,22,25}
        B = {0,1,2,5,6,8,11,12,14,16,22}
    elif order == 156:
        # Balonin et al., arXiv:1708.05098, §4, first propus family.
        A = {0,2,4,7,8,12,13,18,19,20,21,26,27,31,32,35,37}
        B = {0,1,2,3,10,14,17,18,19,21,24,26,27,30,32,36,37}
        D = {0,1,2,3,4,5,9,11,12,15,26,29,31,33,36}
    else:
        raise ValueError("unknown propus source")
    length = order//4
    # A uses y-x, BR/DR use -x-y, and a transposed circulant times R uses x+y.
    blocks = (
        ((A,0,1),(B,-1,1),(B,-1,1),(D,-1,1)),
        ((B,-1,1),(D,1,1),(A,0,-1),(B,1,-1)),
        ((B,-1,1),(A,0,-1),(D,1,-1),(B,1,1)),
        ((D,-1,1),(B,1,-1),(B,1,1),(A,0,-1)),
    )
    rows = []
    for a in range(4):
        for x in range(length):
            row = 0
            for b, (subset, form, sign) in enumerate(blocks[a]):
                for y in range(length):
                    label = y-x if form == 0 else form*(x+y)
                    if (label % length in subset) == (sign == -1):
                        row |= 1 << (length*b+y)
            rows.append(row)
    return normalized(rows)


def _paley52():
    """Symmetric Paley II over F_5[t]/(t²−2), using the norm character."""
    import numpy as np
    from .dyadic_modular_orders import normalized

    conference = np.ones((26,26),dtype=np.int8)
    np.fill_diagonal(conference,0)
    for i in range(25):
        for j in range(25):
            a,b = j%5-i%5, j//5-i//5
            norm = (a*a-2*b*b)%5
            conference[i+1,j+1] = 0 if norm == 0 else (1 if norm in (1,4) else -1)
    eye = np.eye(26,dtype=np.int8)
    matrix = np.block([[conference+eye,conference-eye],[conference-eye,-conference-eye]])
    return normalized(_pack_signs(matrix))


def _pack_signs(matrix):
    import numpy as np
    return tuple(int.from_bytes(line.tobytes(),"little") for line in np.packbits(matrix>0,axis=1,bitorder="little"))


def _site_core(r):
    from .dyadic_modular_orders import gram_report, symmetric_paley, symmetric_paley_ii

    if r in (39, 295, 423):
        if r == 295:
            small = symmetric_paley_ii(73)
        else:
            small = symmetric_paley((r-1)//2)
        size = len(small)
        full = (1 << size)-1
        source = tuple(x | (x << size) for x in small) + tuple(x | ((x ^ full) << size) for x in small)
    elif r in (115,155):
        source = _propus(r+1)
    elif r == 27:
        source = symmetric_paley_ii(13)
    elif r == 51:
        source = _paley52()
    elif r == 627:
        source = symmetric_paley_ii(313)
    else:
        source = symmetric_paley(r)
    report = gram_report(source, 2*(r+1))
    if not report["symmetric"] or report["row_peak"] or source[0] != (1 << (r+1))-1:
        raise ValueError("site source is not a normalized symmetric Hadamard")
    if not all(x & 1 for x in source):
        raise ValueError("site source is missing its positive border column")
    return tuple(x >> 1 for x in source[1:])


def _quaternion(values):
    a,b,c,d = values
    return ((a,b,c,d),(-b,a,-d,c),(-c,d,a,-b),(-d,-c,b,a))


def _line_sum(ch, r):
    size = {"J": r, "D": r-2, "C": -1}[ch[-1]]
    return -size if ch.startswith("-") else size


def _site_data(order, modulus):
    multiplicities, channels = SITE_WITNESSES[order,modulus]
    lengths = [r for r,count in multiplicities for _ in range(count)]
    if 4*sum(lengths) != order:
        raise ValueError("site counts have wrong total order")
    cores = {r:_site_core(r) for r,_ in multiplicities}
    return lengths, channels, cores


def verify_site(order, modulus):
    lengths, channels, _ = _site_data(order, modulus)
    p = order//4
    X = _quaternion((1,1,1,1))
    for i,r in enumerate(lengths):
        same = sum({"J":r, "D":r-4, "C":-1}[ch[-1]] for ch in channels) + 4*(p-r)
        if same % modulus:
            raise ValueError("within-site Gram failed")
        T = _quaternion([_line_sum(ch,r) for ch in channels])
        for s in lengths[:i]:
            U = _quaternion([_line_sum(ch,s) for ch in channels])
            for a in range(4):
                for b in range(4):
                    common = 4*(p-r-s)*int(a == b)
                    left = common + sum(T[a][j]*X[b][j]+X[a][j]*U[b][j] for j in range(4))
                    right = common + sum(T[j][a]*X[j][b]+X[j][a]*U[j][b] for j in range(4))
                    if left % modulus or right % modulus:
                        raise ValueError("between-site row or column Gram failed")
    return dict(order=order, modulus=modulus, number_of_sites=len(lengths),
                source_orders=sorted({r+1 for r in lengths}), both_grams=True)


def packed_site_rows(order, modulus):
    lengths, channels, cores = _site_data(order, modulus)
    X = _quaternion((1,1,1,1))
    outward = [0]*4
    offset = 0
    for r in lengths:
        ones = (1 << r)-1
        for a in range(4):
            for b in range(4):
                if X[a][b] == 1:
                    outward[a] |= ones << (offset+b*r)
        offset += 4*r
    rows = []
    offset = 0
    for r in lengths:
        ones = (1 << r)-1
        keep = ~(((1 << (4*r))-1) << offset)
        for a in range(4):
            for x in range(r):
                value = outward[a] & keep
                choices = {"J":ones, "D":ones ^ (1 << x), "C":cores[r][x]}
                for b,(k,_,_,sign) in enumerate(BLOCKS[a]):
                    ch = channels[k]
                    part = choices[ch[-1]]
                    if (sign < 0) != ch.startswith("-"):
                        part ^= ones
                    value |= part << (offset+b*r)
                rows.append(value)
        offset += 4*r
    return tuple(rows)


def hierarchical_rows_2876():
    """Three upper sites of lengths 270, 51, 398, with symmetric coefficient matrices."""
    from itertools import permutations, product
    import numpy as np

    k = 128

    def primitive(r, names):
        packed = _site_core(r)
        core = np.array([[2*((line >> j)&1)-1 for j in range(r)] for line in packed],dtype=np.int8)
        one = np.ones((r,r),dtype=np.int8)
        bank = {"C":core,"J":one,"D":one-2*np.eye(r,dtype=np.int8)}
        return np.stack([bank[h] for h in names])

    def merge(children,v):
        # For all four coefficient matrices, off-diagonal site rectangles
        # consist of +1. Choose signed component permutations so that
        # every child has the same line sums after subtracting its size.
        sizes = [child.shape[1] for child in children]
        width = sum(sizes)
        target = np.ones((4,width,width),dtype=np.int8)
        offset = 0
        for child,r in zip(children,sizes):
            margins = child.sum(axis=2) % k
            if not np.all(margins == margins[:,:1]) or not np.array_equal(child,child.transpose(0,2,1)):
                raise ValueError("child coefficient margins or symmetry failed")
            want = (np.array(v)+r) % k
            for perm in permutations(range(4)):
                for signs in product((1,-1),repeat=4):
                    if np.array_equal(np.array(signs)*margins[list(perm),0] % k,want):
                        block = np.array(signs,dtype=np.int8)[:,None,None]*child[list(perm)]
                        break
                else:
                    continue
                break
            else:
                raise ValueError("no signed component permutation realizes the merge")
            target[:,offset:offset+r,offset:offset+r] = block
            offset += r
        return target

    site27 = primitive(27,("C","C","J","D"))
    site155 = primitive(155,("C","C","J","D"))
    site51 = primitive(51,("C","J","D","D"))
    lower = (74,76,102,102)
    a = merge([site27]*10,lower)
    b = merge([site27]*9+[site155],lower)
    coeff = merge([a,site51,b],(26,76,126,126))
    matrix = np.block([[block for block in row] for row in _quaternion(coeff)])
    return _pack_signs(matrix)


def verify_hierarchical_2876():
    """Verify all ordinary integer inner products of both sides modulo 128."""
    from .dyadic_modular_orders import gram_report
    return gram_report(hierarchical_rows_2876(),128)


def site_1069():
    """A four-block-width 1069 site with first block row sums (7,7,7,-31) mod 128."""
    import numpy as np

    def primitive(r):
        source = _site_core(r)
        core = np.array([[2*((row >> j)&1)-1 for j in range(r)] for row in source],
                        dtype=np.int8)
        diagonal = np.ones((r,r),dtype=np.int8)-2*np.eye(r,dtype=np.int8)
        return np.stack([-core,-core,-core,-diagonal])

    def join(children):
        width = sum(child.shape[1] for child in children)
        coefficients = np.ones((4,width,width),dtype=np.int8)
        start = 0
        for child in children:
            end = start+child.shape[1]
            coefficients[:,start:end,start:end] = child
            start = end
        return coefficients

    width351 = join([primitive(39)]*9)
    coefficients = join([primitive(423),primitive(295),width351])
    return np.block([list(row) for row in _quaternion(coefficients)])


def hierarchical_rows_6268():
    """Two exact leaves of widths 31 and 575, joined with signed block permutations."""
    from pathlib import Path
    import numpy as np
    from .cooper_wallis_leaves import cooper_wallis_575

    def orient(matrix, signed_rows, signed_columns):
        r = len(matrix)//4
        blocks = matrix.reshape(4,r,4,r)
        rows = np.asarray(signed_rows)
        columns = np.asarray(signed_columns)
        blocks = blocks[np.abs(rows)-1,:,:,:][:,:,np.abs(columns)-1,:]
        return (blocks * np.sign(rows).astype(np.int8)[:,None,None,None]
                * np.sign(columns).astype(np.int8)[None,None,:,None])

    def join(children):
        widths = [blocks.shape[1] for blocks in children]
        width = sum(widths)
        pattern = np.array(_quaternion([1]*4),dtype=np.int8)
        blocks = np.broadcast_to(pattern[:,None,:,None],(4,width,4,width)).copy()
        start = 0
        for child,r in zip(children,widths):
            blocks[:,start:start+r,:,start:start+r] = child
            start += r
        return blocks.reshape(4*width,4*width)

    registry = Path(__file__).resolve().parents[2]/"search/code/williamson_inputs.json"
    entries = json.loads(registry.read_text())["entries"]
    first_rows = next(source["first_rows_pm"] for source in entries if source["order"] == 31)
    indices = np.arange(31)
    cyclic = (indices[None,:]-indices[:,None]) % 31
    coefficients = [np.array([1 if ch == "+" else -1 for ch in word], dtype=np.int8)[cyclic]
                    for word in first_rows]
    h31 = np.block([list(row) for row in _quaternion(coefficients)])
    part31 = orient(h31,(1,-2,4,3),(-1,2,-4,-3))
    h496 = join([part31]*16)
    part496 = orient(h496,(1,-2,-3,4),(-1,2,3,-4))
    h992 = join([part496]*2)
    part992 = orient(h992,(1,4,-2,-3),(-4,1,-3,2))
    h6268 = join([part992,cooper_wallis_575().reshape(4,575,4,575)])
    return _pack_signs(h6268)


def verify_hierarchical_6268():
    """Check all 39,281,556 unordered row and column pairs modulo 128."""
    from .dyadic_modular_orders import gram_report
    return gram_report(hierarchical_rows_6268(),128)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=sorted(set(WITNESSES) | {n for n,_ in SITE_WITNESSES} | {6268}))
    parser.add_argument("--sites", action="store_true", help="verify the site construction")
    parser.add_argument("--hierarchy", action="store_true", help="check every row and column pair at order 2876 (default) or 6268 modulo 128")
    parser.add_argument("--all-pairs", action="store_true", help="check every packed dot product of site matrices")
    args = parser.parse_args()
    if args.hierarchy:
        if args.order not in (None,2876,6268):
            parser.error("--hierarchy supports orders 2876 and 6268")
        verify_hierarchy = verify_hierarchical_6268 if args.order == 6268 else verify_hierarchical_2876
        print(json.dumps(verify_hierarchy(),indent=2))
        raise SystemExit
    if args.all_pairs and not args.sites:
        parser.error("--all-pairs applies to --sites")
    if args.sites:
        from .dyadic_modular_orders import gram_report

        cases = [(n,k) for n,k in SITE_WITNESSES if args.order in (None,n)]
        if not cases:
            parser.error("there is no registered site construction at this order")
        data = [verify_site(n,k) for n,k in cases]
        if args.all_pairs:
            for record,(n,k) in zip(data,cases):
                record["literal"] = gram_report(packed_site_rows(n,k),k)
    else:
        if args.order is not None and args.order not in WITNESSES:
            parser.error("this order uses --sites")
        data = [verify(n) for n in ([args.order] if args.order else sorted(WITNESSES))]
    print(json.dumps(data, indent=2))
