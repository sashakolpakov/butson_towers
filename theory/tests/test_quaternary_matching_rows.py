from itertools import combinations, product

import pytest

from theory.code.quaternary_matching_rows import (
    cancellation_matching_pool, signature_extension_pool, two_anchor_matching_pool,
)
from theory.code.quaternary_matching_extension import append_matched_walsh_rows


def perpendicular(x, y):
    counts = [0, 0, 0, 0]
    for a, b in zip(x, y):
        counts[(a-b) % 4] += 1
    return counts[0] == counts[2] and counts[1] == counts[3]


def projective_words(n):
    return [(0,) + suffix for suffix in product(range(4), repeat=n-1)]


def test_every_normalized_pair_at_six():
    words = projective_words(6)
    ones = (0,) * 6
    successful = 0
    for anchor in words:
        if not perpendicular(ones, anchor):
            continue
        eligible = {w for w in words if perpendicular(ones, w) and perpendicular(anchor, w)}
        pool = two_anchor_matching_pool(ones, anchor)
        exact = signature_extension_pool((ones, anchor))
        assert (pool is not None) == (exact is not None) == bool(eligible)
        if pool is not None:
            successful += 1
            assert pool.projective_size == 4
            assert {pool.row((0, e)) for e in range(4)} <= eligible
            assert exact.base in eligible
    assert successful == 90


def test_cycle_inconsistency_and_unmatched_constraint():
    a = (0,) * 6
    b = (0, 0, 2, 2, 1, 3)
    matching = ((0, 1), (2, 3), (4, 5))
    assert cancellation_matching_pool((a, b), {0: matching, 1: matching}) is None
    prepared = cancellation_matching_pool([a], {0: matching})
    all_rows = [prepared.row((0,) + phases) for phases in product(range(4), repeat=2)]
    subset = (0, 0, 1, 2, 2, 3)
    for row in (b, subset, (0, 0, 0, 2, 2, 2), (0, 2, 0, 2, 0, 2)):
        oracle = [w for w in all_rows if perpendicular(w, row)]
        result = prepared.select([row])
        assert (result in oracle) if oracle else (result is None)
    oracle = [w for w in all_rows if perpendicular(w, subset)]
    assert 0 < len(oracle) < len(all_rows)


def test_signature_dp_is_complete_and_minimizes_unpaired_sites():
    words = projective_words(6)
    for prefix in [((0,) * 6, (0, 0, 2, 2, 1, 3), (0, 1, 0, 2, 3, 2)),
                   ((0, 1, 2, 3, 0, 1),)]:
        assert all(perpendicular(x, y) for x, y in combinations(prefix, 2))
        eligible = [w for w in words if all(perpendicular(w, x) for x in prefix)]
        pool = signature_extension_pool(prefix)
        assert pool.base in eligible

        def unpaired(w):
            counts = {}
            for j in range(len(w)):
                label = tuple((p[j] - prefix[0][j]) % 4 for p in prefix)
                counts.setdefault(label, [0] * 4)[(w[j] - prefix[0][j]) % 4] += 1
            return sum(abs(a-c)+abs(b-d) for a, b, c, d in counts.values())

        assert unpaired(pool.base) == min(map(unpaired, eligible))
        for phases in product(range(4), repeat=len(pool.components)-1):
            assert pool.row((0,) + phases) in eligible


def paley_six():
    def entry(i, j):
        if i == j:
            return 1
        return 0 if 0 in (i, j) or (i - j) % 5 in (1, 4) else 2
    return [tuple(entry(i, j) for j in range(6)) for i in range(6)]


def test_independent_walsh_rotations_and_nontrivial_native_column_gauge():
    first = tuple((j + j//3) % 4 for j in range(54))
    ratio = (0,) * 13 + (2,) * 13 + (1,) * 14 + (3,) * 14
    second = tuple((x+y) % 4 for x, y in zip(first, ratio))
    prefix = (first, second)
    witness = two_anchor_matching_pool(*prefix).base
    result = append_matched_walsh_rows(prefix, witness, paley_six()[:4])
    assert len(result.blocks) >= 4 and len(result.base_rows) == 3
    remaining = set(range(54)) - {j for group in result.blocks for j in group}
    assert remaining
    for group in result.blocks:
        assert len(group) == 8
        restricted = [tuple(row[j] for j in group) for row in (*prefix, *result.base_rows)]
        assert all(perpendicular(restricted[i], restricted[j]) for i in range(5)
                   for j in range(2, 5) if i < j)
    for seeds in product(range(4), repeat=3):
        adjusted = [result.row(i, [(seed * (k + 1) + i * k) % 4
                                   for k in range(len(result.blocks))])
                    for i, seed in enumerate(seeds)]
        assert all(perpendicular(x, y) for x, y in combinations((*prefix, *adjusted), 2))
    assert append_matched_walsh_rows(prefix, witness, paley_six()[:2]) is not None


def test_invalid_matching_or_width():
    with pytest.raises(ValueError):
        cancellation_matching_pool([(0,) * 6], {0: [(0, 1)]})
    with pytest.raises(ValueError):
        cancellation_matching_pool([(0,) * 6], {0: [(0, 1), (1, 2), (3, 4)]})
    with pytest.raises(ValueError):
        two_anchor_matching_pool((0,) * 4, (0, 0, 2, 2))


def test_frequent_adjacent_phases_after_one_choice():
    from theory.code.quaternary_matching_rows import extend_after_uniform_row
    n = 82
    first = tuple(j % 4 for j in range(n))
    witness = tuple((p + 2 * (j % 2)) % 4 for j, p in enumerate(first))
    for real_count in (5, 20, 34):
        imag_count = n // 2 - real_count
        phases = [0, 2] * real_count + [1, 3] * imag_count
        chosen = tuple((p + y) % 4 for p, y in zip(first, phases))
        new = extend_after_uniform_row([first], witness, chosen)
        assert perpendicular(first, new) and perpendicular(chosen, new)
        # Bound the refined imbalance independently in the returned gauge.
        counts = [[0] * 4 for _ in range(4)]
        for p, y, z in zip(first, chosen, new):
            counts[(y-p)%4][(z-p)%4] += 1
        assert sum(abs(a-c) + abs(b-d) for a, b, c, d in counts) <= 12
    assert extend_after_uniform_row([first], witness, witness) is None


def test_odd_repetition_of_a_maximal_prefix():
    rows = [tuple(map(int, s)) for s in ("0000000000", "0211113333",
                                         "0132202200", "0320022210")]
    assert signature_extension_pool(rows) is None
    explicit = tuple(map(int, "032200200222220220220002002001"))
    assert all(perpendicular(explicit, row * 3) for row in rows)


def test_four_row_mask_dependence_forces_width_divisible_by_four():
    real = (1, 0, -1, 0)
    imag = (0, 1, 0, -1)
    for x, y, sign in product(range(4), range(4), (0, 2)):
        z = (x + y + sign) % 4
        value = (1 + real[-x] - imag[-y] - real[-z]
                 - imag[(x-y) % 4] - real[(x-z) % 4] - imag[(y-z) % 4])
        assert value % 4 == 0


def test_polynomial_bound_for_odd_repetition_in_the_original_phase_gauge():
    from theory.code.quaternary_repeated_extension import repeated_quaternary_extension
    square = paley_six()
    assert repeated_quaternary_extension(square) is None
    assert repeated_quaternary_extension([(0,)*6, (0,)*3 + (2,)*3]) is None
    obstructed = [tuple(map(int, s)) for s in ("0000000000", "0211113333",
                                              "0132202200", "0320022210")]
    for prefix in [square[:r] for r in range(1,6)] + [obstructed]:
        n, r = len(prefix[0]), len(prefix)
        gauged = [tuple((e+2*i+3*j) % 4 for j, e in enumerate(row))
                  for i, row in enumerate(prefix)]
        repeat, word = repeated_quaternary_extension(gauged)
        assert repeat % 2 and repeat**2 <= (n-r)**2 * min(2*(n-r),r+1)
        assert len(word) == n*repeat
        assert all(perpendicular(row*repeat, word) for row in gauged)
        if prefix == obstructed:
            assert repeat >= 3


def test_single_and_three_panel_paley_residuals():
    from theory.code.quaternary_matching_extension import _paley_residual
    from theory.code.quaternary_fiber_donors import paley_quaternary_donor
    symmetric = _paley_residual(6, 4)
    assert symmetric == paley_quaternary_donor(5)[:4].tolist()
    skew = _paley_residual(4, 4)
    assert all(skew[i][i] == 0 for i in range(4))
    assert all((skew[i][j]-skew[j][i]) % 4 == 2 for i, j in combinations(range(4),2))
    # 26−1 is composite; the first split is (3,3,17), so each of the
    # first two panels is the real skew case and the third is symmetric.
    mixed = _paley_residual(26, 4)
    assert mixed == [row + row + tail for row, tail in
                     zip(skew, paley_quaternary_donor(17)[:4].tolist())]
    for frame in (skew, symmetric, mixed):
        assert all(perpendicular(x, y) for x, y in combinations(frame,2))
    assert _paley_residual(10,4) is None


@pytest.mark.parametrize("repeats,expected", [(1,1), (2,1), (4,3), (9,3), (12,7)])
def test_end_to_end_batch_from_only_a_gauged_triple(repeats,expected):
    from theory.code.quaternary_matching_extension import extend_quaternary_triple
    given = [tuple((e+j+2*i) % 4 for j,e in enumerate(row*repeats))
             for i,row in enumerate(paley_six()[:3])]
    family = extend_quaternary_triple(iter(iter(row) for row in given))
    assert len(family.base_rows) == expected
    for seed in range(8):
        chosen = [family.row(i, [(seed+i+1)*(j+1) % 4 for j in range(len(family.blocks))])
                  for i in range(expected)]
        assert all(perpendicular(x,y) for x,y in combinations((*given,*chosen),2))
    for block in family.blocks:
        inner = [tuple(row[j] for j in block) for row in (*given,*family.base_rows)]
        assert all(perpendicular(inner[i],inner[j]) for j in range(3,len(inner)) for i in range(j))


def test_end_to_end_accepts_only_orthogonal_triples():
    from theory.code.quaternary_matching_extension import extend_quaternary_triple
    with pytest.raises(ValueError):
        extend_quaternary_triple(paley_six()[:2])
    with pytest.raises(ValueError):
        extend_quaternary_triple([(0,)*4]*3)


def test_supplied_protected_panels_need_only_joint_orthogonality():
    from theory.code.quaternary_matching_extension import append_repeated_donor_slabs
    prefix = [tuple(j % 4 for j in range(20))]
    donor = [(0,0), (0,2)]
    packets = [[(0,0),(1,3)]]
    common = (0,0,2,2)
    opposite = (2,2,0,0)
    witness = (0,0,0,0)
    slabs = [((common,common),witness), ((common,opposite),witness)]
    family = append_repeated_donor_slabs(prefix, packets, donor, slabs)
    assert len(family.blocks) == 1 and len(family.blocks[0]) == 8
    for a,b in product(range(4),repeat=2):
        pair = (family.row(0,[a]),family.row(1,[b]))
        assert all(perpendicular(x,y) for x,y in combinations((*prefix,*pair),2))
    with pytest.raises(ValueError):
        append_repeated_donor_slabs(prefix, packets, donor, [slabs[0]]*2)


def test_indexed_real_donor_and_panel_criterion():
    from theory.code.quaternary_matching_extension import _real_donor_rows
    for order in (4,12,40):
        rows = _real_donor_rows(order,4)
        assert all(e in (0,2) for row in rows for e in row)
        assert all(perpendicular(x,y) for x,y in combinations(rows,2))


@pytest.mark.parametrize("width,height,protected", [(608,48,416),(878,96,494),(1222,144,646)])
def test_actual_prime_panels_and_complement_in_original_coordinates(width,height,protected):
    import numpy as np
    from theory.code.quaternary_matching_extension import extend_quaternary_triple
    from theory.code.quaternary_triple_extension import _LOCAL_DONORS
    fours, sixes = (width//4,0) if width % 4 == 0 else ((width-6)//4,1)
    rows = []
    for i in range(3):
        seed = tuple(map(int,_LOCAL_DONORS[0][i]))*fours + tuple(map(int,_LOCAL_DONORS[2][i]))*sixes
        rows.append(tuple((x+3*j+i)%4 for j,x in enumerate(seed)))
    family = extend_quaternary_triple(rows)
    assert (len(family.base_rows),len(family.blocks)) == (height,1)
    assert len(family.blocks[0]) == protected
    chosen = [family.row(i, [(3*i+1)%4]) for i in range(height)]
    frame = np.array((*rows,*chosen))
    mask = np.zeros(width,dtype=bool)
    mask[list(family.blocks[0])] = True
    for piece in (frame[:,mask],frame[:,~mask]):
        real = np.array([1,0,-1,0],dtype=np.int32)[piece]
        imag = np.array([0,1,0,-1],dtype=np.int32)[piece]
        gram_real = real @ real.T + imag @ imag.T
        gram_imag = imag @ real.T - real @ imag.T
        assert np.all(gram_real[:3,3:] == 0)
        assert np.all(gram_imag[:,3:] == 0)
        assert np.array_equal(gram_real[3:,3:], piece.shape[1]*np.eye(height,dtype=np.int32))
