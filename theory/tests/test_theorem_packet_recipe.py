import json

import numpy as np
import pytest

from theory.code import doubling_block_packets as planner
from theory.code.complementary_matrix_packets import cyclic_evaluation, spread_packet
from theory.code.theorem_packet_recipe import decode_plan, encode_plan


def test_rebuilt_elementary_exteriors_preserve_dense_entry_ordering():
    for n in (2, 3, 5, 9, 18, 27):
        original = planner.theorem_exact_plan(n)
        recipe = encode_plan(original, "exact", n, 0, 0)
        rebuilt, _, _ = decode_plan(json.loads(json.dumps(recipe)))
        packet = original.packet()
        np.testing.assert_array_equal(rebuilt.packet().taps, packet.taps)
        np.testing.assert_array_equal(rebuilt.packet().colours, packet.colours)


@pytest.mark.parametrize("kind", ["exact", "weak", "interval"])
def test_cli_replay_preserves_large_signs_and_interval_padding_without_search(kind, tmp_path, capsys, monkeypatch):
    quotient = (1 << 300) + 2
    n = 1 + ((1 + (quotient << 64)) << 16)
    source = {"exact": [str(n)], "weak": ["--weak", str(quotient)], "interval": ["--interval", "140"]}[kind]
    if kind == "interval":
        order = 144
    elif kind == "weak":
        order = quotient << (planner.weak_allowance(quotient) + 5)
    else:
        order = n << 9
    path = tmp_path / "recipe.json"
    options = ["--entry", str(order-1), str(order-1), "--entry", str(order-1), str(order-2)]
    monkeypatch.setattr("sys.argv", ["packet", *source, "--seed", "0", "--save-plan", str(path), *options])
    planner.main()
    previous = json.loads(capsys.readouterr().out)
    assert previous["order"] == order
    assert path.stat().st_size < 5000
    record = json.loads(path.read_text())
    assert record["kind"] == kind
    if kind == "interval":
        assert record["extra_walsh_doublings"] == 1
        base = planner.theorem_exact_plan(9).packet()
        padded = np.kron([[1, 1], [1, -1]], cyclic_evaluation(spread_packet(base)))
        assert [e["value"] for e in previous["entries"]] == list(padded[-1, [-1, -2]])

    def no_search(*args, **kwargs):
        pytest.fail("replay called a planner or initialized randomness")

    for attr in ("find_weak_witness", "theorem_order_above", "theorem_weak_packet", "theorem_exact_plan",
                 "exact_plan", "weak_packet", "SystemRandom", "Random"):
        monkeypatch.setattr(planner, attr, no_search)
    monkeypatch.setattr("sys.argv", ["packet", "--replay-plan", str(path), *options])
    planner.main()
    assert json.loads(capsys.readouterr().out) == previous


@pytest.mark.parametrize("bad", [
    {"format": "different"}, {"order": 23}, {"extra_walsh_doublings": True},
    {"extra_exponent": 3}, {"target": 0}, {"kind": "interval", "target": 24},
    {"packet": 3}, {"packet": {"shift": 1, "chunks": []}},
    {"packet": {"shift": 10**100, "chunks": [1]}}, {"packet": {"centre": 1, "exteriors": [1]}},
])
def test_rejects_invalid_recipe_or_inconsistent_dimensions(bad):
    recipe = encode_plan(planner.theorem_exact_plan(3), "exact", 3, 0, 0)
    with pytest.raises(ValueError):
        decode_plan({**recipe, **bad})
