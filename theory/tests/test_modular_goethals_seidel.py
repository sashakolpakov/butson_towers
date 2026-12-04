from itertools import combinations

from theory.code.modular_goethals_seidel import WITNESSES, correlations, negative_positions, sign_entry, verify


def test_128_modular_certificates_at_all_literal_displacements():
    for order, (power, masks) in WITNESSES.items():
        report = verify(order)
        m = order//4
        assert report["checked_displacements"] == m
        assert report["largest_ordinary_correlation"] >= 128
        seq = negative_positions(m,power,masks)
        for s in (1,m//3,m//2,m-1):
            # Direct signs and cyclic indexing, independent of packed rotation.
            assert sum((1-2*((row >> i)&1))*(1-2*((row >> ((i+s)%m))&1))
                       for row in seq for i in range(m)) % 128 == 0


def test_full_array_integer_gram_and_sign_convention():
    # Use arbitrary, deliberately noncomplementary sequences to expose the
    # signed reversals even when a correct Gram would happen to be diagonal.
    m = 7
    seq = (3, 87, 53, 108)
    gram = correlations(m,seq)
    matrix = [[sign_entry(m,seq,i,j) for j in range(4*m)] for i in range(4*m)]
    for lines in (matrix, list(zip(*matrix))):
        for i,j in combinations(range(4*m),2):
            expected = gram[(j-i)%m] if i//m == j//m else 0
            assert sum(a*b for a,b in zip(lines[i],lines[j])) == expected


def test_quaternion_sites_and_source_grams():
    from theory.code.modular_goethals_seidel import SITE_WITNESSES, packed_site_rows, verify_site

    for (n,k),(sizes,_) in SITE_WITNESSES.items():
        assert verify_site(n,k)["both_grams"]
        rows = packed_site_rows(n,k)
        # Representatives meet each fibre, each quaternion coordinate, both
        # ends of the site, and multiple offsets within the same fibre.
        sample = []
        offset = 0
        for r,count in sizes:
            for i in range(count):
                sample.extend(offset+a*r+x for a in range(4) for x in (0,1,r-1))
                offset += 4*r
        for i,j in combinations(sample,2):
            assert (n-2*(rows[i]^rows[j]).bit_count())%k == 0


def test_hierarchical_mod128_order_2876():
    from theory.code.modular_goethals_seidel import verify_hierarchical_2876

    report = verify_hierarchical_2876()
    assert report["order"] == 2876 and report["row_column_pairs"] == 8268500
    assert report["row_peak"] > 0 and report["column_peak"] > 0


def test_hierarchical_mod128_order_6268_gluing():
    from theory.code.modular_goethals_seidel import hierarchical_rows_6268

    n = 6268
    rows = hierarchical_rows_6268()
    assert len(rows) == n and all(0 <= line < 1 << n for line in rows)
    # Check the rows at both ends of every leaf in every quaternion block.
    sample = [a*1567+offset+j for a in range(4)
              for offset,width in [(31*i,31) for i in range(32)]+[(992,575)]
              for j in (0,width-1)]
    columns = [sum(((row >> j)&1) << i for i,row in enumerate(rows)) for j in sample]
    for lines in ([rows[i] for i in sample], columns):
        assert all((n-2*(x^y).bit_count())%128 == 0 for x,y in combinations(lines,2))
