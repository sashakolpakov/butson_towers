import json
from random import Random

import numpy as np
import pytest

from theory.code import doubling_block_packets as planner
from theory.code.complementary_matrix_entries import IndexedHadamard
from theory.code.complementary_matrix_packets import cyclic_evaluation, spread_packet


def test_small_exact_targets_and_binary_fallback_without_legacy_search(monkeypatch):
    def no_legacy(*args):
        pytest.fail("theorem planner called the bounded planner")

    monkeypatch.setattr(planner, "certificate_plan", no_legacy)
    for n in range(1, 257):
        assert planner.theorem_exact_plan(n).length == n
        weak, e = planner.theorem_weak_packet(n)
        assert weak.length == n and e == 0
        assert weak.width_exponent <= 2 * n.bit_length() + 1
    for n in (2, 3, 9, 18):
        packet = planner.theorem_exact_plan(n).packet()
        dense = cyclic_evaluation(spread_packet(packet))
        np.testing.assert_array_equal(dense @ dense.T, len(dense) * np.eye(len(dense), dtype=int))

    # Even after a fruitless smooth search the binary recipe remains linear in digit count.
    monkeypatch.setattr(planner, "find_weak_witness", lambda *a, **kw: None)
    odd = (1 << 777) - 1
    weak, e = planner.theorem_weak_packet(odd)
    assert e == 0 and weak.length == odd and len(weak.pieces) == 776
    assert all(piece.width_exponent == 1 and not piece.multipliers for piece in weak.pieces)
    assert IndexedHadamard(weak).entry(0, 0) in (-1, 1)


def test_true_ternary_split_uses_the_deterministic_finder_for_group_children(monkeypatch):
    calls = []
    find = planner.find_weak_witness

    def recorded(n, *, outer, rng):
        calls.append((n, outer))
        return find(n, outer=outer, rng=rng)

    class ZeroDraws:
        def getrandbits(self, bits):
            return 0

    monkeypatch.setattr(planner, "find_weak_witness", recorded)
    # The systematic first pair is (1, 1), leaving a power of three.
    # Its grouped factors are non-dyadic and reach the inner planner.
    n = 2 + 3**190
    packet, excess = planner.theorem_weak_packet(n, rng=ZeroDraws())
    assert calls[0] == (n, True)
    assert calls[1:] and all(not outer and g < n for g, outer in calls[1:])
    assert excess == planner.weak_allowance(n) and packet.length == n << excess
    assert len(packet.exteriors) == 2


def test_exact_low_bit_wrapping_after_a_genuine_large_search():
    quotient = (1 << 300) + 2
    h = 1 + (quotient << 64)
    length = 1 + (h << 16)
    packet = planner.theorem_exact_plan(length, rng=Random(0))
    assert packet.length == length and packet.width_exponent == 9
    outer, = packet.exteriors[0].chunks
    weak, = outer.exteriors[0].chunks
    assert outer.length == h and weak.length == quotient << planner.weak_allowance(quotient)
    matrix = IndexedHadamard(packet)
    assert matrix.order.bit_length() == 390
    assert [matrix.entry(matrix.order - 1, matrix.order - i) for i in (1, 2)] == [1, -1]


def test_interval_cli_entries_include_the_extra_walsh_factor(monkeypatch, capsys):
    order, packet, padding = planner.theorem_order_above(140)
    assert (order, packet.length, padding) == (144, 9, 1)
    dense = cyclic_evaluation(spread_packet(packet.packet()))
    expected = np.kron([[1, 1], [1, -1]], dense)
    monkeypatch.setattr("sys.argv", ["packets", "--interval", "140", "--entry", "81", "3",
                                     "--entry", "81", "75", "--verify"])
    planner.main()
    data = json.loads(capsys.readouterr().out)
    assert data["order"] == 144 and data["gap"] == 4 and data["verified"]
    assert data["extra_walsh_doublings"] == 1
    assert [e["value"] for e in data["entries"]] == [expected[81, j] for j in (3, 75)]


@pytest.mark.parametrize("args", [
    ["0", "--theorem"], ["--interval", "40", "--weak"], ["--interval", "3", "9"],
    ["--theorem", "15", "--trials", "3"],
])
def test_cli_rejects_conflicting_modes_and_invalid_targets(monkeypatch, args):
    monkeypatch.setattr("sys.argv", ["packets", *args])
    with pytest.raises(SystemExit) as error:
        planner.main()
    assert error.value.code == 2
