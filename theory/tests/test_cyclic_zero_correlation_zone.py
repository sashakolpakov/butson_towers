from random import Random

from theory.code.cyclic_zero_correlation_zone import P, _layout, _pieces, _sum_block, build


def test_non_dyadic_square_block():
    assert _pieces(10, 16) == [10]
    word = _sum_block(10, 3, -1)
    assert len(word) == 100
    for axis in range(4):
        assert sum(sign for j, sign in word if j == axis) == (-10 if axis == 3 else 0)
    for lag in range(1, len(word)):
        assert sum(a * b for (i, a), (j, b) in zip(word, word[lag:]) if i == j) == 0


def test_inclusive_zone_wraps_in_both_parities():
    for roots in ((61, -1, 3, 4), (57, -6, 4, -5)):
        m = sum(value ** 2 for value in roots)
        word, width = build(m, roots)
        assert width >= 16
        assert all(axis in range(4) and sign in (-1, 1) for axis, sign in word)
        assert all((word[i][0] in P) == (word[-i][0] in P) for i in range(m))
        for axis, target in enumerate(roots):
            assert sum(sign for j, sign in word if j == axis) == target
        for lag in range(1, width + 1):
            rotated = word[lag:] + word[:lag]
            assert sum(a * b for (i, a), (j, b) in zip(word, rotated, strict=True)
                       if i == j) == 0


def test_common_factor_offsets_and_balanced_signs():
    roots, m, width, scale = (61, -1, 3, 4), 3747, 16, 4
    blocks = _layout(m, roots, width, scale, Random(941))
    word, _ = build(m, roots, width, scale=scale, rng=Random(941))
    assert word == [letter for block in blocks for letter in block]
    assert all((word[j][0] in P) == (word[-j][0] in P) for j in range(m))
    pos = 0
    high, low = [], set()
    for block in blocks:
        if len(block) >= scale:
            high.append((pos, len(block), block[0][0] in P))
        else:
            low.update(range(pos, pos + len(block)))
        pos += len(block)
    exceptional = {0}
    for p, di, plane_i in high:
        for q, dj, plane_j in high:
            if plane_i == plane_j and p != q:
                exceptional.update((q - p + scale * k) % m
                                   for k in range(1 - di // scale, dj // scale))
    outside = set(range(m)) - exceptional
    assert len(low) == 11 and len(outside) == 18
    for s in outside | set(range(1, width + 1)):
        total = high_total = 0
        for i, (axis, sign) in enumerate(word):
            j = (i + s) % m
            if word[j][0] == axis:
                product = sign * word[j][1]
                total += product
                if i not in low and j not in low:
                    high_total += product
        if s in outside:
            assert high_total == 0
            assert abs(total) <= 2 * len(low)
        if 1 <= s <= width:
            assert total == 0
