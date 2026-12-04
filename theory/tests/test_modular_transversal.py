from functools import reduce
import json
from math import gcd
from random import Random
import subprocess
import sys

import pytest

from theory.code.modular_transversal import (
    quality_starter, regularize_symmetric, run_transversal, symmetric_crop,
)
from theory.code.signed_gram_threshold import defect, transpose


PALEY12 = (4095, 1141, 2281, 467, 933, 1865, 3729, 3363, 2631, 1167, 2333, 571)


def test_principal_square_crop_with_nonsymmetric_hadamard():
    assert transpose(PALEY12) != PALEY12
    rows, labels, cert = symmetric_crop(PALEY12, 143, Random(91))
    assert cert["row_gram_checked"] and cert["column_gram_checked"]
    assert labels == list(range(1, 144))
    assert tuple(rows) == transpose(rows)
    assert all(row >> i & 1 and row.bit_count() == 71 for i, row in enumerate(rows))
    assert all(143 - 2*(a ^ b).bit_count() == -1
               for i, a in enumerate(rows) for b in rows[:i])
    for target in (-1, 3):
        adjusted, stats = regularize_symmetric(rows, target)
        assert adjusted == list(transpose(adjusted))
        assert all(r >> i & 1 and 2*r.bit_count()-143 == target for i, r in enumerate(adjusted))
        assert stats["max_changed_entries_per_line"] == max((x ^ y).bit_count()
                                                            for x, y in zip(rows, adjusted))


@pytest.mark.parametrize("length", [2, 3, 4, 5, 13, 14, 15, 16])
def test_one_large_move_and_both_integer_grams(length):
    report = run_transversal(length, seed=3)
    n = report["real_order"]
    rows = [(1 << n)-1] + [1 | (int(x, 16) << 1) for x in report["final_core_rows_hex"]]
    selected = report["selected_core_rows"]
    active = int(report["active_core_columns_hex"], 16)
    assert len(selected) == active.bit_count() == 4*length+2
    assert active == 3 + sum(1 << (3+2*j) for j in range(4*length))
    for label, masks in (("row", rows), ("column", transpose(rows))):
        assert masks[0] == (1 << n)-1
        assert all(x.bit_count() == n//2 for x in masks[1:])
        entries = [abs(x) for line in defect(masks) for x in line]
        assert all(x % 8 == 0 for x in entries)
        assert report["final"][label] == dict(energy=sum(x*x for x in entries),
                                              peak=max(entries), offdiagonal_gcd=reduce(gcd, entries))
    if length == 15:
        assert (report["initial"]["row"]["energy"], report["final"]["row"]["energy"]) == (2012672, 222976)
    # The regular blocks retain an exact singular value 2. Check both legs
    # using the actual matrix, independently of its block-sum description.
    t = 0 if length % 2 == 0 else (1 if length % 4 == 3 else -1)
    left = [0, 0, -t, t] + [0, 0, 0, 0, -1, 0, 0, 1]*length
    right = [0, -t, 0, t] + [0, 0, 0, 0, 1, 0, 0, -1]*length
    for masks, vector, expected in ((rows, right, left), (transpose(rows), left, right)):
        for mask, entry in zip(masks, expected):
            assert sum((2*((mask >> j) & 1)-1)*v for j, v in enumerate(vector)) == 2*entry


def test_parity_rules_and_distinct_sources():
    crop, _, _ = symmetric_crop(PALEY12, 19, Random(11))
    starter, _, _ = quality_starter(crop)
    for i, row in enumerate(starter.orientations):
        assert sum(row) % 2 == 0 and row[i] == (starter.types[i] == 0)
        for j, bit in enumerate(row):
            assert bit ^ starter.orientations[j][i] == (starter.types[i] & starter.types[j]).bit_count() % 2
    first = run_transversal(9, seed=7, source=PALEY12)
    second = run_transversal(9, seed=8, source=PALEY12)
    assert first["retained_square_indices"] != second["retained_square_indices"]
    assert first["source_certificate"]["order"] == 12


def test_unrepaired_skew_blocks_preserve_the_move_and_change_its_short_direction():
    report = run_transversal(14, skew="crop", seed=3)
    assert report["final"]["row"]["energy"] == report["final"]["column"]["energy"] == 584704
    assert report["final"]["both_grams_mod8_verified"]
    n = report["real_order"]
    rows = [(1 << n)-1] + [1 | (int(x, 16) << 1) for x in report["final_core_rows_hex"]]
    left = [0]*4 + [0, 0, 0, 0, -1, 0, 0, 1]*14
    squared_error = sum((sum((2*((r >> j) & 1)-1)*(-v) for j, v in enumerate(left))-2*w)**2
                        for r, w in zip(rows, left))
    assert squared_error == 192


@pytest.mark.parametrize("length", [13, 14, 15])
def test_forced_border_correlations_for_an_unregularized_skew_block(length):
    report = run_transversal(length, skew="crop")
    n = report["real_order"]
    rows = [(1 << n)-1] + [1 | (int(x, 16) << 1) for x in report["final_core_rows_hex"]]
    source = [int(x, 16) for x in report["source_certificate"]["rows_hex"]]
    crop, _, _ = symmetric_crop(source, length, Random(report["seed"]))
    t = 0 if length % 2 == 0 else (1 if length % 4 == 3 else -1)
    for i, mask in enumerate(crop):
        skew_sum = 2*mask.bit_count()-length
        assert n-2*(rows[3] ^ rows[4+8*i]).bit_count() == 8*t
        assert n-2*(rows[2] ^ rows[8+8*i]).bit_count() == 4*(skew_sum-t)


def test_infeasible_regular_target_and_invalid_crop_are_rejected():
    with pytest.raises(ValueError, match="infeasible"):
        regularize_symmetric([1, 2, 4], 1)
    with pytest.raises(ValueError, match="crop length"):
        run_transversal(144, source=PALEY12)
    with pytest.raises(ValueError, match="border"):
        run_transversal(4, source=[x ^ 1 for x in PALEY12])


def test_direct_symmetric_principal_crop_checks_source_and_changes_only_diagonal():
    source = [sum(1 << j for j in range(8) if (i & j).bit_count() % 2 == 0) for i in range(8)]
    rows, retained, cert = symmetric_crop(source, 6, Random(3), mode="symmetric")
    assert cert["order"] == 8 and 0 not in retained and len(set(retained)) == 6
    for i, a in enumerate(retained):
        for j, b in enumerate(retained):
            assert (rows[i] >> j) & 1 == (i == j or (source[a] >> b) & 1)
    with pytest.raises(ValueError, match="symmetric Hadamard"):
        run_transversal(7, source=PALEY12, source_mode="symmetric")
    with pytest.raises(ValueError, match="crop length"):
        run_transversal(8, source=source, source_mode="symmetric")


def test_direct_certificate_cli(tmp_path):
    source = tmp_path / "source.json"
    source.write_text(json.dumps({"rows_hex": ["0xf", "0x5", "0x3", "0x9"]}))
    output = tmp_path / "walk.json"
    subprocess.run([sys.executable, "-m", "theory.code.modular_transversal", "--length", "3",
                    "--source", str(source), "--source-mode", "symmetric", "--output", str(output)],
                   check=True)
    report = json.loads(output.read_text())
    assert report["source_mode"] == "symmetric"
    assert report["retained_source_indices"] == [1, 2, 3] and report["positive_diagonal_edits"] == 2
    assert report["final"]["both_grams_mod8_verified"]
    assert report["final"]["row"]["energy"] == report["final"]["column"]["energy"] == 6912
