import json
from math import prod
from random import Random

import pytest

from theory.code.complementary_matrix_packets import check_grams, spread_packet
from theory.code.doubling_block_packets import (
    SmoothTripleSearch, doubling_block_centre, exact_plan, main, normalized_odd_plan, weak_allowance,
    weak_packet, weak_sum_plan,
)
from theory.code.friable_packet_lengths import certificate_plan


def test_product_reuses_width_across_ternary_corrections():
    # Precision rises through 1, 2, 4 and 8. Both 13 and 49 use the
    # three-term coefficient 3=1+1+1. Their widths can be shared.
    representative, e, centre = doubling_block_centre(3959, 8, direct_ternary=True)
    assert [p.length for p in centre.chunks] == [3, 13, 49]
    assert [p.width_exponent for p in centre.chunks] == [3, 7, 7]
    assert representative == 1911 and (3959 - representative) // 256 == 8
    assert centre.width_exponent == 7 and e == 2
    assert centre.length == (1911 << 2)
    plan, e = normalized_odd_plan(3959, 8, direct_ternary=True)
    assert len(plan.exteriors) == 3
    assert plan.length == 3959 << e
    with pytest.raises(ValueError, match="dense replay exceeds"):
        plan.packet()


def test_exact_outer_wrap_with_proof_precision_and_two_corrections():
    odd = (1 << 15) + 7
    n = (odd << 6) + 1
    plan = exact_plan(n)
    assert plan.length == n and plan.centre.length == 1
    exterior, = plan.exteriors
    outer, = exterior.chunks
    assert [f.length for f in outer.centre.chunks] == [3, 13]
    assert outer.centre.width_exponent == 5 and outer.centre.length == 78
    assert outer.length == 2 * odd and exterior.shift == 5
    assert len(outer.exteriors) == 1 and plan.width_exponent == 21
    legacy = exact_plan(n, direct_ternary=True)
    assert legacy.length == n and len(legacy.exteriors[0].chunks[0].exteriors) == 3


def test_literal_common_width_product_and_final_wrap():
    _, e, centre = doubling_block_centre(27, 4)
    assert e == 1 and centre.length == 54 and centre.width_exponent == 3
    for plan in (centre, exact_plan(9), exact_plan(18)):
        packet = plan.packet()
        check_grams(packet.taps, 2 * plan.length)
        check_grams(spread_packet(packet), packet.width * plan.length)


def test_every_small_residue_and_short_quotients():
    for bits in range(1, 9):
        for residue in range(1, 1 << bits, 2):
            # Supply a high bit so every requested precision is in range.
            target = (1 << bits) + residue
            representative, e, centre = doubling_block_centre(target, bits)
            assert representative % (1 << bits) == residue
            assert representative.bit_length() <= 3 * bits
            assert e <= (bits - 1).bit_length()
            assert centre.length == representative << e
    for odd, count in ((1, 0), (5, 1), (9, 1)):
        plan, e = normalized_odd_plan(odd, 1 if odd == 1 else 2)
        assert plan.length == odd << e
        assert len(getattr(plan, "exteriors", ())) == count
    for n in range(1, 129):
        assert exact_plan(n).length == n


def test_invalid_precision_and_sieve_limit():
    with pytest.raises(ValueError, match="odd integer"):
        doubling_block_centre(4, 2)
    with pytest.raises(ValueError, match="precision"):
        doubling_block_centre(3, 3)
    with pytest.raises(ValueError, match="representative exceeds"):
        normalized_odd_plan(11, 4)
    with pytest.raises(ValueError, match="exceeds the sieve limit"):
        normalized_odd_plan(3959, 8, max_quotient=4, direct_ternary=True)
    with pytest.raises(ValueError, match="positive integer"):
        exact_plan(0)


def test_flexible_children_exhaust_the_two_exterior_budgets():
    g = 1 << 64
    n = 3 * g * g
    assert weak_allowance(n) == 6 and weak_allowance(g) == 2
    children = []

    def child(value):
        children.append(value)
        return certificate_plan(value << 2), 2

    plan, e = weak_sum_plan(n, [[2] * 128] * 3, child)
    assert children == [g] * 6
    assert e == 6 and plan.length == n << e
    assert plan.centre.shift == 3 and plan.centre.length == g * g << 6
    assert [p.shift for p in plan.exteriors] == [2, 2]
    assert all(p.length == g * g << 5 for p in plan.exteriors)
    assert plan.width_exponent == 5
    with pytest.raises(ValueError, match="dense replay exceeds"):
        plan.packet()


def test_single_flexible_packet_is_absorbed_in_both_positions():
    g = 1 << 64
    quotient = 3 * g
    witnesses = {quotient: [[2] * 64] * 3}
    with pytest.raises(ValueError, match="exceeds the sieve limit"):
        weak_packet(quotient)
    plan, e = weak_packet(quotient, max_quotient=2, witnesses=witnesses)
    assert e == 2 and plan.length == quotient << 2
    # Natural precision is 16; the high quotient uses the above witness.
    h = 1 + (quotient << 16)
    target = 1 + (h << 8)
    full = exact_plan(target, max_quotient=2, witnesses=witnesses)
    outer, = full.exteriors[0].chunks
    high, = outer.exteriors
    assert full.length == target and outer.length == h
    assert high.shift == 14 and high.chunks[0].length == quotient << 2

    # Force an odd weak coefficient at the precision step 128 -> 256.
    coefficient = g + 3
    h = (1 << 256) + (coefficient << 128) + 1
    representative, e, centre = doubling_block_centre(
        h, 256, witnesses={coefficient: [[2] * 64, [], [2]]}, max_quotient=2)
    correction, = centre.chunks
    piece, = correction.exteriors
    assert representative == 1 + (coefficient << 128) and e == 0
    assert piece.shift == 126 and piece.chunks[0].length == coefficient << 2


def test_short_trailing_group_and_bad_witnesses():
    g = 1 << 64
    n = 3 * (3 * g)
    seen = []

    def exact(value):
        seen.append(value)
        return certificate_plan(value), 0

    weak_sum_plan(n, [[2] * 64 + [3]] * 3, exact)
    assert seen == [3 * g] * 3
    with pytest.raises(ValueError, match="do not add up"):
        weak_sum_plan(n, [[g], [g], [g]], exact)
    with pytest.raises(ValueError, match="native allowance"):
        weak_sum_plan(3 * g, [[g]] * 3, lambda u: (certificate_plan(u << 3), 3))
    with pytest.raises(ValueError, match="declared exponent"):
        weak_sum_plan(3 * g, [[g]] * 3, lambda u: (certificate_plan(u), 1))
    with pytest.raises(ValueError, match="insufficient dyadic allowance"):
        weak_sum_plan(3 * g, [[g]] * 3, lambda u: (certificate_plan(u << 2), 2))


def test_cli_accepts_large_supplied_factors_without_a_sieve(tmp_path, capsys, monkeypatch):
    n = 3 << 64
    witness = tmp_path / "factors.json"
    witness.write_text(json.dumps({str(n): [[2] * 64] * 3}))
    monkeypatch.setattr("sys.argv", ["packet", str(n), "--weak", "--witnesses", str(witness),
                                    "--max-quotient", "2"])
    main()
    data = json.loads(capsys.readouterr().out)
    assert data["extra_exponent"] == 2 and data["length"] == n << 2
    assert data["order"] == n << 7 and data["verified"] is False


def test_sampled_witness_replays_an_exact_length(tmp_path, capsys, monkeypatch):
    quotient = (1 << 48) + 21
    length = 1 + ((1 + (quotient << 16)) << 8)
    file = tmp_path / "sample.json"
    cli = ["packet", str(length), "--max-quotient", "2"]
    monkeypatch.setattr("sys.argv", cli + ["--sample-witnesses", str(file), "--seed", "13",
                                          "--factor-bound", "65536", "--trials", "30000"])
    main()
    sampled = json.loads(capsys.readouterr().out)
    data = json.loads(file.read_text())
    assert list(data) == [str(quotient)]
    assert sum(map(prod, data[str(quotient)])) == quotient
    assert sampled["length"] == length and sampled["extra_exponent"] == 0
    monkeypatch.setattr("sys.argv", cli + ["--witnesses", str(file)])
    main()
    assert json.loads(capsys.readouterr().out) == sampled


def test_failed_sampling_keeps_previous_replay(tmp_path, monkeypatch):
    file = tmp_path / "previous.json"
    file.write_text("{}\n")
    monkeypatch.setattr("sys.argv", ["packet", str((1 << 48) + 21), "--weak", "--seed", "13",
                                    "--factor-bound", "2", "--trials", "1",
                                    "--sample-witnesses", str(file)])
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 2 and file.read_text() == "{}\n"
    search = SmoothTripleSearch(7, 10, Random(3))
    assert search._factor(1) == []
    assert search._factor(2*5*7**3) == [2, 5, 7, 7, 7]
    assert search._factor(3*11) is None
