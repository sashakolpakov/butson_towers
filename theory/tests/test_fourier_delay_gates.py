from collections import defaultdict
from fractions import Fraction

import pytest


FIRST, SECOND, THREE = (0,), (1,), (0, 1, 2)


def circuit(order, length, beta):
    shift = beta ^ (((length - 1) // 2) % 2)
    # G+beta = (s+beta) + x+x^3+...+x^(m-2). The folded bits repeat
    # if m grows by 4q, since the added exponent list repeats twice.
    bits = shift ^ beta
    for exponent in range(1, length % (4 * order) - 1, 2):
        bits ^= 1 << (exponent % order)
    exponents = [j for j in range(order) if (bits >> j) & 1]
    assert len(exponents) % 2 == 0
    gates = []
    for i, j in zip(exponents[::2], exponents[1::2]):
        gates.extend(((FIRST, i), (THREE, j - i), (FIRST, -j)))
    return gates + [(FIRST, shift), (SECOND, 1)]


def apply_gates(seed, gates):
    """Use finite Laurent coefficients, retaining negative exponents exactly."""
    words = [{0: Fraction(x)} if x else {} for x in seed]
    for selected, delay in gates:
        projection = defaultdict(Fraction)
        for i in selected:
            for j, value in words[i].items():
                projection[j] += value / len(selected)
        for i in selected:
            updated = defaultdict(Fraction, words[i])
            for j, value in projection.items():
                updated[j] -= value
                updated[j + delay] += value
            words[i] = {j: value for j, value in updated.items() if value}
    return words


def correlations(words):
    result = defaultdict(Fraction)
    for word in words:
        for j, a in word.items():
            for k, b in word.items():
                result[k - j] += a * b
    return {j: value for j, value in result.items() if value}


def fold(words, order):
    result = [[Fraction(0)] * order for _ in words]
    for row, word in zip(result, words):
        for j, value in word.items():
            row[j % order] += value
    return result


def class_parities(order, length):
    return [((length + order - 1 - j) // order) % 2 for j in range(order)]


@pytest.mark.parametrize("q", [1, 3, 4, 8, 9, 12])
def test_norm_and_delay_parities_before_clearing_denominators(q):
    for beta in (0, 1):
        seed = (1, beta, beta, 0)
        for length in range(1, 4 * q, 2):
            gates = circuit(q, length, beta)
            count = sum(selected == THREE for selected, _ in gates)
            assert count <= q // 2
            words = apply_gates(seed, gates)
            assert correlations(words) == {0: 1 + 2 * beta}
            assert all((v * 3**count).denominator == 1 for w in words for v in w.values())
            # Every denominator is odd, so its residue modulo two is one.
            parity = [sum(col).numerator % 2 for col in zip(*fold(words, q))]
            assert parity == class_parities(q, length)


def test_common_plane_congruences_across_odd_and_dyadic_towers():
    seed = (3**7 * 25, 1, -1, 0)
    plane = (0, 1, -1, 0)
    length = 3 * sum(v * v for v in seed)
    reference = apply_gates(plane, [(SECOND, 1)])
    saw_denominator = False
    for q in (3, 4, 8, 9, 12):
        gates = circuit(q, length, 1)
        assert apply_gates(plane, gates) == reference
        count = sum(selected == THREE for selected, _ in gates)
        impulse = apply_gates((1, 0, 0, 0), gates)
        saw_denominator |= any(v.denominator > 1 for w in impulse for v in w.values())
        output = apply_gates(seed, gates)
        for word, target in zip(output, reference):
            for j in word.keys() | target.keys():
                delta = word.get(j, 0) - target.get(j, 0)
                assert delta.denominator == 1
                assert delta % (25 * 3**(7 - count)) == 0
    assert saw_denominator


@pytest.mark.parametrize("odd_scalar", [1, 3])
def test_strip_norm_three_and_glue_at_order_twelve(odd_scalar):
    seed = (27, 1, -1, 0)
    reduced_norm = sum(v * v for v in seed)
    length = odd_scalar**2 * 3 * reduced_norm
    assert (reduced_norm % 4, length % 4) == (3, 1)
    q = 12
    low, high = [
        fold(apply_gates(seed, circuit(d, length, 1)), q)
        for d in (4, 12)
    ]
    assert low != high
    glued = []
    for a, b in zip(low, high):
        # e=(1+x^4+x^8)/3 selects the conductors 1,2,4. Use b at 3,6,12.
        row = [b[j] + sum(a[(j-i) % q] - b[(j-i) % q] for i in (0, 4, 8)) / 3
               for j in range(q)]
        assert all(c.denominator == 1 for c in row)
        glued.append([int(c) for c in row])
    assert glued != low and glued != high

    left_quaternion = ((1, -1, -1, 0), (1, 1, 0, 1), (1, 0, 1, -1), (0, -1, 1, 1))
    scaled = [[odd_scalar * sum(a * b for a, b in zip(row, column)) for column in zip(*glued)]
              for row in left_quaternion]
    assert [sum(c) % 2 for c in zip(*scaled)] == class_parities(q, length)
    walsh = [[(-1)**((i & j).bit_count()) for j in range(4)] for i in range(4)]
    words = []
    for row in walsh:
        margins = [sum(a * b for a, b in zip(row, c)) for c in zip(*scaled)]
        signs = [0] * length
        for j, margin in enumerate(margins):
            sites = range(j, length, q)
            assert abs(margin) <= len(sites) and (len(sites) + margin) % 2 == 0
            positives = (len(sites) + margin) // 2
            for i, site in enumerate(sites):
                signs[site] = 1 if i < positives else -1
        words.append([sum(signs[j::q]) for j in range(q)])
    gram = [sum(row[j] * row[(j+s) % q] for row in words for j in range(q))
            for s in range(q)]
    assert gram == [4 * length] + [0] * (q - 1)
