import pytest

from theory.code.gram_support_repair import repair_endpoint, repair_support, walsh_control
from theory.code.signed_gram_threshold import both_grams, transpose


@pytest.mark.parametrize("ell,expected_switches", [(1, 1), (2, 4), (3, 16)])
def test_walk_endpoint_replays_disjoint_legal_switches(ell, expected_switches):
    rows = list(walsh_control(ell))
    n = len(rows)
    report = repair_endpoint({"target_order": n, "final_core_rows_hex":
                              [hex(x >> 1) for x in rows[1:]]})
    assert report["status"] == "rectangle_repaired"
    assert report["support_product"] == 2 * n
    assert len(report["defective_rows"]) == len(report["defective_columns"]) == 2 << ell
    switches = report["switches_full_zero_based"]
    assert len(switches) == expected_switches
    cells = set()
    margins = [n] + [n // 2] * (n-1)
    for i, j, x, y in switches:
        assert len({i, j}) == len({x, y}) == 2
        pair = (1 << x) | (1 << y)
        for a in (i, j):
            assert (rows[a] & pair).bit_count() == 1
            for b in (x, y):
                assert (a, b) not in cells
                cells.add((a, b))
        rows[i] ^= pair
        rows[j] ^= pair
        assert [r.bit_count() for r in rows] == margins
        assert [c.bit_count() for c in transpose(rows)] == margins
    assert cells == {(i, j) for i in report["rectangle_rows"]
                     for j in report["rectangle_columns"]}
    both_grams(rows)
    assert report["rows_hex"] == [hex(x) for x in rows]
    assert repair_endpoint(report)["status"] == "already_hadamard"


def test_unrestricted_rectangle_and_outside_threshold():
    rows = [x ^ 7 for x in walsh_control(2)]
    report = repair_support(rows)
    assert report["status"] == "rectangle_repaired"
    assert not report["normalized_fixed_margins"]
    assert not report["switches_full_zero_based"]
    mask = sum(1 << j for j in report["rectangle_columns"])
    for i in report["rectangle_rows"]:
        rows[i] ^= mask
    both_grams(rows)
    assert [hex(x) for x in rows] == report["rows_hex"]
    assert repair_support([0] * 8)["status"] == "outside_certified_threshold"


def test_unequal_row_and_column_support_sizes():
    rows = [sum(1 << j for j in range(16) if (i & j).bit_count() % 2 == 0)
            for i in range(16)]
    rectangle_columns = sum(1 << j for j in (0, 2, 4, 6))
    for i in (0, 1):
        rows[i] ^= rectangle_columns
    report = repair_support(rows)
    assert len(report["defective_rows"]) == 4
    assert len(report["defective_columns"]) == 8
    assert len(report["rectangle_rows"]) == 2
    assert len(report["rectangle_columns"]) == 4
    both_grams(tuple(int(x, 16) for x in report["rows_hex"]))


def test_corrupt_walk_endpoint_cannot_be_reported_as_verified():
    with pytest.raises(ValueError, match="disagrees"):
        repair_endpoint({"real_order": 12, "final_core_rows_hex": ["0"] * 7})
    with pytest.raises(ValueError, match="incorrect margins"):
        repair_endpoint({"final_core_rows_hex": ["0"] * 7})
    with pytest.raises(ValueError, match="invalid walk core mask"):
        repair_endpoint({"final_core_rows_hex": ["80"] * 7})
