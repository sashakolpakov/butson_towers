"""Portable theorem packets. An integer leaf is its dyadic length.

A shift/chunks node multiplies the child packets in order at their largest
native width, then doubles the length to 2**(shift-1) times their product.
A centre/exteriors node wraps each exterior around the preceding packet.
"""

from math import prod

from theory.code.complementary_matrix_lengths import ExactLengthPlan, PacketPlan
from theory.code.friable_packet_lengths import FactoredExterior, FriableLengthPlan
from theory.code.smooth_packet_witnesses import weak_allowance


FORMAT = "butson-towers/theorem-packet-v1"


def _encode(packet):
    if isinstance(packet, PacketPlan) and not packet.multipliers:
        return packet.length
    if isinstance(packet, ExactLengthPlan):
        # Repeated single-factor products of shift one preserve each exterior verbatim.
        return {"centre": packet.centre, "exteriors": [
            {"shift": 1, "chunks": [_encode(piece)]} for piece in packet.pieces]}
    if isinstance(packet, FactoredExterior):
        return {"shift": packet.shift, "chunks": [_encode(chunk) for chunk in packet.chunks]}
    if isinstance(packet, FriableLengthPlan):
        return {"centre": _encode(packet.centre), "exteriors": [_encode(p) for p in packet.exteriors]}
    raise ValueError("expected a packet from the theorem planner")


def encode_plan(plan, kind, target, exponent, padding):
    return {"format": FORMAT, "kind": kind, "target": target, "extra_exponent": exponent,
            "extra_walsh_doublings": padding, "order": plan.length << (plan.width_exponent + padding),
            "packet": _encode(plan)}


def _decode(node, max_length):
    if type(node) is int and 0 < node <= max_length and not (node & (node - 1)):
        return PacketPlan(0, node.bit_length() - 1, ())
    if not isinstance(node, dict):
        raise ValueError("expected a positive dyadic leaf or a packet operation")
    if node.keys() == {"shift", "chunks"}:
        shift, chunks = node["shift"], node["chunks"]
        if (type(shift) is not int or not isinstance(chunks, list)
                or not 1 <= len(chunks) <= shift <= max_length.bit_length()):
            raise ValueError("invalid shift or factor count in packet product")
        parts = tuple(_decode(chunk, max_length) for chunk in chunks)
        if prod(p.length for p in parts) > max_length >> (shift - 1):
            raise ValueError("packet product exceeds the declared order")
        return FactoredExterior(shift, parts)
    if node.keys() == {"centre", "exteriors"} and isinstance(node["exteriors"], list):
        centre = _decode(node["centre"], max_length)
        exteriors = tuple(_decode(p, max_length) for p in node["exteriors"])
        if any(not isinstance(p, FactoredExterior) for p in exteriors):
            raise ValueError("expected factored exteriors in a packet wrap")
        result = FriableLengthPlan(centre, exteriors)
        if result.length > max_length:
            raise ValueError("packet wrap exceeds the declared order")
        return result
    raise ValueError("unrecognized packet operation")


def decode_plan(record):
    fields = {"format", "kind", "target", "extra_exponent", "extra_walsh_doublings", "order", "packet"}
    if not isinstance(record, dict) or record.keys() != fields or record["format"] != FORMAT:
        raise ValueError("expected a version-one theorem packet recipe")
    kind, target, order = record["kind"], record["target"], record["order"]
    exponent, padding = record["extra_exponent"], record["extra_walsh_doublings"]
    if any(type(n) is not int or n < 1 for n in (target, order)):
        raise ValueError("target and order must be positive integers")
    if any(type(n) is not int or not 0 <= n < order.bit_length() for n in (exponent, padding)):
        raise ValueError("invalid packet or Walsh exponent")
    plan = _decode(record["packet"], order)
    bits = plan.width_exponent + padding
    if bits >= order.bit_length() or plan.length << bits != order:
        raise ValueError("declared order disagrees with the packet and Walsh factor")
    if kind == "interval":
        if exponent or not plan.length % 2 or not 0 < order - target <= (1 << bits):
            raise ValueError("the order disagrees with its dyadic interval rounding")
    elif kind in ("exact", "weak"):
        if (padding or exponent > (weak_allowance(target) if kind == "weak" else 0)
                or target << exponent != plan.length):
            raise ValueError("target or excess disagrees with the packet length")
    else:
        raise ValueError("expected an exact, weak or interval recipe")
    return plan, exponent, padding
