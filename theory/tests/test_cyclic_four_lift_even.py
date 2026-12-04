import pytest

from theory.code.cyclic_four_lift import audit
from theory.code.cyclic_four_lift_even import (
    build,
    build_with_window,
    long_mask,
    short_reflection,
    window_mask,
)


def test_both_folded_masks_give_exact_norm_and_lag_congruences():
    for h in range(2, 194, 2):
        word = build(h, seed=13)
        sums, correlations = audit(word)
        assert len(word) == 2 * h + 1
        assert sum(value * value for value in sums) == len(word)
        assert sum(correlations) == 0
        assert all(value % 4 == 0 for value in correlations)
        assert short_reflection(word[:h + 1]) == [
            int(word[h + 1 + i][1] != word[-1 - i][1]) for i in range(h // 2)
        ]


def test_even_mask_obeys_folded_ring_equation():
    for t in (2, 4, 6, 12, 16, 42, 70):
        axis, difference = long_mask(t)
        h = 2 * t
        assert axis[0] == axis[t] == difference[0] == difference[t] == 0
        assert all(axis[i] == axis[-i] and difference[i] == difference[-i] for i in range(h))
        correction = [p ^ r for p, r in zip(axis, difference)]
        for i in range(h):
            convolution = sum(axis[j] * correction[(i - j) % h] for j in range(h))
            assert convolution % 2 == axis[i] * correction[i]


def test_reproducible_signs_and_input_range():
    assert build(118, seed=91) == build(118, seed=91)
    assert build(118, seed=91) != build(118, seed=92)
    for h in (0, 17):
        with pytest.raises(ValueError, match="even integer"):
            build(h)


def test_exact_terminal_window_and_total_sums_for_both_parities():
    for t, width in ((100, 1), (201, 3), (400, 5), (501, 8)):
        h = 2 * t
        word = build_with_window(h, width, seed=43)
        sums, correlations = audit(word)
        assert sum(s * s for s in sums) == 2 * h + 1
        assert correlations[-(width + 1):] == [0] * (width + 1)
        assert all(value % 4 == 0 for value in correlations)
        long_word, short_word = word[:h + 1], word[h + 1:]
        for i in range(width):
            assert short_word[i][1] == long_word[i][1]
            assert short_word[-1 - i][1] == -long_word[h - 1 - i][1]
    default = build_with_window(800, seed=43)
    assert audit(default)[1][-(400 // 32 + 1):] == [0] * (400 // 32 + 1)
    with pytest.raises(ValueError, match="disjoint"):
        build_with_window(402, 10)


def test_thickened_holes_satisfy_the_folded_identity():
    for t, radius in ((100, 2), (141, 3)):
        axis, reflection = window_mask(t, radius)
        h = 2 * t
        correction = [p ^ r for p, r in zip(axis, reflection)]
        for i in range(h):
            assert axis[i] == axis[-i] and reflection[i] == reflection[-i]
            product = sum(axis[j] * correction[(i - j) % h] for j in range(h))
            assert product % 2 == axis[i] * correction[i]
        assert not any(axis[:radius + 1] + reflection[:radius + 1])


def test_dyadic_boundary_and_telescoping_fixed_short_sum():
    # Build the dyadic words by their polynomial recursion, independently
    # of the adjacent-bit formula used by the generator.
    p, q = [1], [1]
    while len(p) < 32:
        p, q = p + q, p + [-s for s in q]
    for lag in range(1, len(p)):
        assert sum(a * b for word in (p, q)
                   for a, b in zip(word, word[lag:])) == 0
    h = 2000
    for width in (23, 24, 30, 31):
        word = build_with_window(h, width, seed=82)
        long_word, short_word = word[:h + 1], word[h + 1:]
        assert [s for _, s in long_word[:width + 1]] == p[:width + 1]
        assert [s for _, s in long_word[h - width:h]] == p[1:width + 1][::-1]
        assert [s for _, s in short_word[:width]] == p[:width]
        assert [s for _, s in short_word[-width:]] == [-s for s in p[1:width + 1][::-1]]
        fixed = sum(s for _, s in short_word[:width] + short_word[-width:])
        assert fixed == p[0] - p[width]
        sums, correlations = audit(word)
        assert sum(s * s for s in sums) == 2 * h + 1
        assert correlations[-(width + 1):] == [0] * (width + 1)
