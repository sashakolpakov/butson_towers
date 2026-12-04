from itertools import combinations

import pytest

from theory.code.paired_yang_product import (
    PairedSource,
    audit_product,
    controls,
    goethals_seidel_rows,
    homometric_repairs,
    paired_yang_product,
)


def test_all_three_control_orders_and_full_row_audits():
    expected = (((5, 7), 140, 29), ((5, 11), 220, 31), ((11, 11), 484, 69))
    for (left, right), (group, order, count) in zip(controls(), expected, strict=True):
        moduli, channels = paired_yang_product(left, right)
        assert audit_product(moduli, channels) == {
            "moduli": group, "order": order, "positive_product_sites": count,
            "row_pairs_checked": order * (order - 1) // 2,
        }


def test_h484_uses_the_direct_product_and_literal_matrix_rows():
    left, right = controls()[2]
    moduli, channels = paired_yang_product(left, right)
    assert moduli == (11, 11)
    # Check one documented GS entry in each of the four types of block.
    rows = goethals_seidel_rows(moduli, channels)
    u, v = (7, 2), (3, 8)
    i, j = 11*u[0] + u[1], 11*v[0] + v[1]
    def pos(x, y):
        return (x % 11)*11 + y % 11
    a, b, c, d = channels
    entries = ((0, 0, a[pos(v[0]-u[0], v[1]-u[1])]),
               (0, 1, b[pos(-v[0]-u[0], -v[1]-u[1])]),
               (1, 2, -d[pos(v[0]+u[0], v[1]+u[1])]),
               (3, 1, -c[pos(v[0]+u[0], v[1]+u[1])]))
    for block_row, block_col, sign in entries:
        assert 1 - 2*((rows[121*block_row+i] >> (121*block_col+j)) & 1) == sign
    assert len(rows) == 484 and all(x.bit_length() <= 484 for x in rows)
    assert all((x ^ y).bit_count() == 242 for x, y in combinations(rows, 2))
    # Flattening the labels into one cyclic group gives correlation 20 at lag one.
    assert sum(w[i] * w[(i+1) % 121] for w in channels for i in range(121)) == 20
    with pytest.raises(ValueError, match="periodic correlation 20"):
        audit_product((121,), channels)


def test_signed_axis_pairing_and_recentering():
    original = (1, 2, 3, 1, 4, 3, 3, -4, -1, 4, -1)
    axes = (3, 1, 4, 2)
    relabeled = tuple((1 if v > 0 else -1)*axes[abs(v)-1] for v in original)
    shifted = relabeled[-4:] + relabeled[:-4]
    assert PairedSource.from_word((11,), shifted, axes=axes, center=(4,)) == controls()[2][0]
    with pytest.raises(ValueError, match="invariant"):
        PairedSource.from_word((11,), shifted, axes=axes)
    with pytest.raises(ValueError, match="permutation"):
        PairedSource.from_word((11,), shifted, axes=(1, 1, 3, 4))
    with pytest.raises(ValueError, match="one integer coordinate"):
        PairedSource.from_word((11,), shifted, center=(1, 2))


def test_odd_group_alphabet_pair_partition_and_correlation_gates():
    with pytest.raises(ValueError, match="odd cyclic"):
        PairedSource.from_word((2,), (1, 2))
    with pytest.raises(ValueError, match="one signed axis"):
        PairedSource.from_word((3,), (1, 0, 2))
    with pytest.raises(ValueError, match="four channels"):
        PairedSource((3,), ((1, 1, 1),))
    with pytest.raises(ValueError, match="ternary integer"):
        PairedSource((1,), ((1,), (True,), (0,), (0,)))
    with pytest.raises(ValueError, match="complementary supports"):
        PairedSource((1,), ((1,), (0,), (0,), (1,)))
    with pytest.raises(ValueError, match="periodic correlation"):
        PairedSource.from_word((3,), (1, 1, 1))
    with pytest.raises(ValueError, match="lengths"):
        PairedSource.from_base(((1,), (1,), (1,), (1,)))
    with pytest.raises(ValueError, match="binary integer"):
        PairedSource.from_base(((1, 1), (1, 1), (0,), (1,)))
    with pytest.raises(ValueError, match="periodic correlation"):
        PairedSource.from_base(((1, 1), (1, 1), (1,), (1,)))


def test_homometry_and_centered_profiles_on_three_product_groups():
    for (a, b), width, match_count in zip(controls(), (35, 55, 121), (1, 0, 0), strict=True):
        profiles, trials, repairs = homometric_repairs(*paired_yang_product(a, b))
        assert profiles == (0, 0, 0, 0, 0, match_count)
        assert len(trials) == 4 and all(count == (2 * width)**2 for count, _ in trials)
        assert repairs == ()


def test_homometric_replacement_and_actual_three_factor_hadamard():
    five = controls()[0][0]
    three = PairedSource.from_base(((1, 1), (1, -1), (1,), (1,)))
    groups, channels = paired_yang_product(five, three)
    profiles, trials, repairs = homometric_repairs(groups, channels)
    assert profiles == (2, 2, 2, 2, 7, 1)
    assert all(count == 900 for count, _ in trials)
    assert [sum(r.omitted == i for r in repairs) for i in range(4)] == [2, 2, 2, 3]
    paired = [r for r in repairs if r.source is not None]
    assert len(paired) == 8 and all(r.trivial_homometry for r in paired)
    repair = next(r for r in paired if r.omitted == 0
                  and r.motions == (((1, 1), -1), ((1, 0), -1)))
    assert (repair.axes, repair.center) == ((1, 4, 2, 3), (0, 1))
    q, r, s, t = channels
    def at(word, x, y):
        return word[3*(x % 5) + y % 3]
    assert all(at(q, x+2, y+2) == at(r, x, y)*at(s, 1-x, 1-y)*at(t, 1-x, -y)
               for x in range(5) for y in range(3))
    assert audit_product(*paired_yang_product(repair.source, three)) == {
        "moduli": (5, 3, 3), "order": 180, "positive_product_sites": 13,
        "row_pairs_checked": 16110,
    }
    nontrivial = [r for r in repairs if not r.trivial_homometry]
    assert len(nontrivial) == 1 and nontrivial[0].source is None
    assert nontrivial[0].omitted == 3
    assert nontrivial[0].motions == (((2, 1), -1), ((0, 1), -1))
