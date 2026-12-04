import pytest

from theory.code.cyclic_support_parity import sign_fiber, support_fiber, support_gcd


def masks(fiber):
    if fiber is None:
        return set()
    values = {fiber.particular}
    for v in fiber.basis:
        values |= {x ^ v for x in values}
    assert len(values) == fiber.count
    return values


def labels(m, a, b):
    return [2 * ((a >> j) & 1) + ((b >> j) & 1) for j in range(m)]


def matching_edges(axes):
    m = len(axes)
    return [[(j, (j + s) % m) for j in range(m) if axes[j] == axes[(j + s) % m]]
            for s in range(1, (m + 1) // 2)]


@pytest.mark.parametrize("m", [5, 7])
def test_all_unsigned_words(m):
    for a in range(1 << m):
        expected = {b for b in range(1 << m)
                    if all(len(row) % 2 == 0 for row in matching_edges(labels(m, a, b)))}
        assert (support_gcd(m, a) == 1) == bool(expected)
        assert masks(support_fiber(m, a)) == expected
        if expected:
            assert len(expected) == 1 << ((m + 1) // 2)
        fixed = {b for b in expected if b & 1 and not (b >> 2) & 1}
        assert masks(support_fiber(m, a, fixed={0: 1, 2: 0})) == fixed


def test_reciprocal_factors():
    # At length seven A=1+z+z^3 contains just one of the two reciprocal factors.
    assert support_gcd(7, 0b1011) == 1
    # At length nine A=z(1+z+z^2) contains the self-reciprocal third-root factor.
    assert support_gcd(9, 0b1110) == 0b111
    assert not any(all(len(row) % 2 == 0 for row in matching_edges(labels(9, 0b1110, b)))
                   for b in range(1 << 9))


@pytest.mark.parametrize("m,first_bits", [(5, range(32)), (7, (1, 11, 42))])
def test_sign_fibers_against_integer_correlations(m, first_bits):
    for a in first_bits:
        for b in range(1 << m):
            axes = labels(m, a, b)
            edges = matching_edges(axes)
            if any(len(row) % 2 for row in edges):
                assert sign_fiber(m, a, b) is None
                continue
            expected = set()
            sums = {}
            for u in range(1 << m):
                signs = [1 - 2 * ((u >> j) & 1) for j in range(m)]
                if all(sum(signs[i] * signs[j] for i, j in row) % 4 == 0 for row in edges):
                    expected.add(u)
                    sums[u] = tuple(sum(s for x, s in zip(axes, signs) if x == color)
                                    for color in range(4))
            assert masks(sign_fiber(m, a, b)) == expected
            if expected:
                target = sums[max(expected)]
                matching_sums = {u for u in expected
                                 if all((v - t) % 4 == 0 for v, t in zip(sums[u], target))}
                assert masks(sign_fiber(m, a, b, target_sums=target)) == matching_sums


def test_empty_length_and_infeasible_targets():
    with pytest.raises(ValueError):
        support_fiber(0, 0)
    with pytest.raises(ValueError):
        sign_fiber(4, 1, 0)
    with pytest.raises(ValueError):
        support_fiber(7, 1 << 7)
    with pytest.raises(ValueError):
        support_fiber(7, 0, fixed={7: 1})
    assert masks(support_fiber(1, 0)) == {0, 1}
    assert sign_fiber(1, 0, 0, target_sums=(5, 0, 0, 0)) is None
    assert sign_fiber(1, 0, 0, target_sums=(0, 0, 0, 0)) is None
    assert masks(sign_fiber(1, 0, 0, target_sums=(-1, 0, 0, 0))) == {1}
