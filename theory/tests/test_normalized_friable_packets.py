import json

import numpy as np
import pytest

from theory.code.complementary_matrix_packets import check_grams, spread_packet
from theory.code.low_bit_packets import low_bit_packet
from theory.code.normalized_friable_packets import (
    _parameters, generate, main, normalized_odd_plan, replay,
)


def test_nontrivial_normalization_padding_and_exact_length():
    # P=3 with physical length 6. The extra factor two also inflates the
    # three-term quotient decomposition before it is wrapped on this centre.
    plan, e = normalized_odd_plan(15, 2, 2, [[1], [1], [1]])
    assert e == 1 and plan.centre.odd_part == 3 and plan.centre.length == 6
    assert [piece.length for piece in plan.exteriors] == [4, 4, 4]
    assert plan.length == 15 << e

    shorter, e = normalized_odd_plan(7, 2, 2, [[1]])
    packet = shorter.packet()
    assert e == 1 and packet.length == 14 and packet.width == 32
    check_grams(packet.taps, 2 * packet.length)
    dense = spread_packet(packet)
    assert np.all(np.abs(dense) == 1)
    check_grams(dense, packet.width * packet.length)


@pytest.mark.parametrize("n,b,a", [(29, 1, 2), (60, 4, 3)])
def test_final_wrap_absorbs_the_normalization_even_with_a_dyadic_quotient(n, b, a):
    outer = {"bits": 2, "arity": 2, "summands": [[1]]}
    plan = replay({"length": n, "shift": 2, "centre": b, "outer": outer})
    assert plan.length == n
    piece, = plan.exteriors
    assert piece.length == 7 << (a - 1) and piece.chunks[0].length == 14
    if n == 29:
        packet = plan.packet()
        check_grams(packet.taps, 2 * 29)


def test_generator_replays_nested_arithmetic_and_both_parities():
    def inspect(node):
        if isinstance(node, int):
            return node
        n = node["length"]
        k = node["shift"]
        b = inspect(node["centre"])
        assert b == 1 + (n - 1) % (1 << k)
        gap = n - b
        a = (gap & -gap).bit_length() - 1
        h = gap >> a
        outer = node["outer"]
        if isinstance(outer, dict) and "bits" in outer:
            bits = outer["bits"]
            low = low_bit_packet(h, bits, outer["arity"])
            assert a > low.dyadic_exponent
            assert len(outer["summands"]) == 3
            total = 0
            for chunks in outer["summands"]:
                value = 1
                for chunk in chunks:
                    value *= inspect(chunk)
                total += value
            assert h == low.odd_part + (total << bits)
        else:
            assert inspect(outer) == h
        return n

    for n in (1, 6, 7, 32, 257, 1307, 4094, 4095):
        tree = generate(n, leaf_cutoff=5)
        assert inspect(tree) == n == replay(json.loads(json.dumps(tree))).length
    assert "summands" in generate(1307, leaf_cutoff=5)["outer"]


def test_proof_parameters_bound_arity_depth_and_asymptotic_subproblems():
    # These are bit counts, so checking the formulas needs no enormous target.
    for t in (1 << 100, 1 << 5000):
        depth, arity = _parameters(t)
        assert arity**depth >= t and (arity // 2)**depth < t
        k = (arity - 1) * depth + 1
        bits = t // (4 * arity * (depth + 1))
        assert k < t // 3 and bits >= 2
        assert arity * depth * bits <= t // 4
        assert t // bits <= 8 * arity * (depth + 1)


def test_invalid_normalized_or_final_certificate():
    outer = {"bits": 2, "arity": 2, "summands": [[1]]}
    with pytest.raises(ValueError, match="insufficient dyadic shift"):
        replay({"length": 15, "shift": 1, "centre": 1, "outer": outer})
    with pytest.raises(ValueError, match="summands disagree"):
        replay({"length": 29, "shift": 2, "centre": 1, "outer": dict(outer, summands=[[2]])})
    with pytest.raises(ValueError, match="positive residue"):
        replay({"length": 29, "shift": 2, "centre": 2, "outer": outer})
    with pytest.raises(ValueError, match="odd part"):
        replay({"length": 29, "shift": 2, "centre": 1, "outer": 9})
    with pytest.raises(ValueError, match="leaf cutoff"):
        generate(6, leaf_cutoff=0)


def test_generator_cli_outputs_a_replayable_certificate(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr("sys.argv", ["normalized_friable_packets", "--generate", "67"])
    main()
    path = tmp_path / "packet.json"
    path.write_text(capsys.readouterr().out)
    monkeypatch.setattr("sys.argv", ["normalized_friable_packets", str(path)])
    main()
    result = json.loads(capsys.readouterr().out)
    assert result["length"] == 67 and result["order"] == 67 << result["width_exponent"]
