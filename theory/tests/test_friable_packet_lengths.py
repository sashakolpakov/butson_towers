import json
from math import prod

import numpy as np
import pytest

from theory.code.complementary_matrix_packets import check_grams, cyclic_evaluation, spread_packet
from theory.code.friable_packet_lengths import (
    certificate_plan, friable_length_plan, generate_friable_certificate, main,
)


@pytest.mark.parametrize("shift,chunks", [(2, [3, 2]), (3, [2, 3]), (4, [3])])
def test_common_width_products_and_exact_dyadic_padding(shift, chunks):
    value = int(np.prod(chunks))
    plan = friable_length_plan((value << shift) + 1, shift, 1, [chunks])
    exterior, = plan.exteriors
    packet = exterior.packet()
    assert packet.length == exterior.length == value << (shift - 1)
    assert packet.width == 1 << exterior.width_exponent
    check_grams(packet.taps, 2 * packet.length)
    full = spread_packet(plan.packet())
    assert full.shape == (plan.length, 1 << plan.width_exponent, 1 << plan.width_exponent)
    assert np.all(np.abs(full) == 1)
    check_grams(full, plan.length << plan.width_exponent)


def test_multiple_wraps_arbitrary_centre_and_full_cyclic_evaluation():
    plan = friable_length_plan(7, 1, 3, [[1], [1]])
    assert plan.length == 7
    assert plan.width_exponent == plan.centre.width_exponent + 4
    dense = spread_packet(plan.packet())
    # Laurent lags check the two-wrap construction; the smaller certificate
    # also checks the ordinary matrix obtained by cyclic evaluation.
    check_grams(dense, plan.length << plan.width_exponent)
    small = friable_length_plan(5, 1, 1, [[2]])
    square = cyclic_evaluation(spread_packet(small.packet()))
    assert np.all(np.abs(square) == 1)
    np.testing.assert_array_equal(square @ square.T, len(square)*np.eye(len(square)))
    np.testing.assert_array_equal(square.T @ square, len(square)*np.eye(len(square)))


def test_three_positive_summands_at_a_large_symbolic_shift():
    factors = [[2, 2, 3], [3, 5], [7, 11]]
    shift = 400
    length = (sum(map(prod, factors)) << shift) + 5
    plan = friable_length_plan(length, shift, 5, factors)
    assert plan.length == length
    assert [piece.length >> (shift - 1) for piece in plan.exteriors] == [12, 15, 77]
    with pytest.raises(ValueError, match="entry budget"):
        plan.packet()
    assert friable_length_plan(8, shift, 8, []).width_exponent == 1


def test_zero_remainder_uses_a_doubled_summand_as_the_centre():
    plan = friable_length_plan(12, 2, 0, [[1, 2], [1]])
    assert plan.centre.length == 8
    assert plan.length == 12
    packet = plan.packet()
    check_grams(packet.taps, 24)
    check_grams(spread_packet(packet), 12 << plan.width_exponent)


@pytest.mark.parametrize("args", [
    (5, 0, 1, [[4]]), (0, 1, 1, []), (3, 1, 0, [[1]]),
    (3, 1, 1, [[]]), (3, 1, 1, [[1, 1]]), (3, 1, 1, [[True]]),
    (3, 1, 1, [[-1]]), (4, 1, 1, [[1]]), (3, 10**30, 1, [[1]]),
])
def test_invalid_certificates(args):
    with pytest.raises(ValueError):
        friable_length_plan(*args)


def test_recursive_centre_and_chunk_are_replayed_and_validated():
    three = {"length": 3, "shift": 1, "centre": 1, "summands": [[1]]}
    root = {"length": 9, "shift": 1, "centre": three, "summands": [[three]]}
    plan = certificate_plan(json.loads(json.dumps(root)))
    assert plan.width_exponent == 7
    check_grams(plan.packet().taps, 18)
    for broken in [
        dict(root, centre=dict(three, shift=2)),
        dict(root, summands=[[dict(three, centre=2)]]),
        dict(root, centre=dict(three, extra=1)),
        dict(root, centre=root, summands=[]),
    ]:
        with pytest.raises(ValueError):
            certificate_plan(broken)


def test_generated_ternary_tree_replays_to_its_exact_length():
    cutoff = 5
    root = generate_friable_certificate(4095, cutoff)

    def audit(node, parent):
        if isinstance(node, int):
            assert 0 < node < parent
            assert node <= cutoff or node & (node - 1) == 0
            return node
        length, shift = node["length"], node["shift"]
        assert length < parent and len(node["summands"]) == 3
        centre = audit(node["centre"], length) if node["centre"] else 0
        sizes = []
        for factors in node["summands"]:
            assert 1 <= len(factors) <= shift
            sizes.append(prod(audit(chunk, length) for chunk in factors))
        assert divmod(length, 1 << shift) == (sum(sizes), centre)
        return length

    assert isinstance(root["centre"], dict)
    assert any(isinstance(chunk, dict) for term in root["summands"] for chunk in term)
    assert audit(root, 4096) == certificate_plan(root).length == 4095


def test_generator_minimizes_the_smoothness_bound_on_small_quotients():
    def largest_prime(value):
        p, largest = 2, 1
        while value > 1:
            if value % p == 0:
                largest = p
                value //= p
            else:
                p += 1
        return largest

    for length in range(35, 80, 2):
        node = generate_friable_certificate(length)
        total = length >> node["shift"]
        values = [prod(chunks) for chunks in node["summands"]]
        assert max(map(largest_prime, values)) == min(
            max(map(largest_prime, (a, b, total - a - b)))
            for a in range(1, total - 1) for b in range(1, total - a)
        )


@pytest.mark.parametrize("args", [(0, 5), (True, 5), (7, 4), (7, 5.5)])
def test_generator_validates_its_input(args):
    with pytest.raises(ValueError):
        generate_friable_certificate(*args)


def test_json_replay(tmp_path, capsys, monkeypatch):
    cert = tmp_path / "certificate.json"
    cert.write_text(json.dumps({"length": 11, "shift": 2, "centre": 3, "summands": [[2]]}))
    monkeypatch.setattr("sys.argv", ["friable_packet_lengths", str(cert), "--verify"])
    main()
    result = json.loads(capsys.readouterr().out)
    assert result == {"length": 11, "width_exponent": 5, "order": 352, "verified": True}
    monkeypatch.setattr("sys.argv", ["friable_packet_lengths", "--generate", "67"])
    main()
    generated = json.loads(capsys.readouterr().out)
    cert.write_text(json.dumps(generated))
    monkeypatch.setattr("sys.argv", ["friable_packet_lengths", str(cert)])
    main()
    result = json.loads(capsys.readouterr().out)
    assert result["length"] == 67 and result["order"] == 67 << result["width_exponent"]
