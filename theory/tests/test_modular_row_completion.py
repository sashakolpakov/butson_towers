import pytest

from theory.code.modular_row_completion import repair_modular_rows
from theory.code.signed_gram_threshold import both_grams, transpose


def walsh(n):
    return tuple(sum(1 << j for j in range(n) if (i & j).bit_count() % 2 == 0)
                 for i in range(n))


def test_two_sided_mod128_lift_with_sixty_four_replaceable_rows():
    n, k = 256, 64
    original = walsh(n)
    changed = tuple(word ^ ((1 << k) - 1) if i < k else word for i, word in enumerate(original))
    for lines in (changed, transpose(changed)):
        products = {n - 2 * (left ^ right).bit_count()
                    for i, left in enumerate(lines) for right in lines[:i]}
        assert products == {-128, 0}
    repaired, mask = repair_modular_rows(changed, range(k), 128)
    assert mask.bit_count() == k
    assert repaired == original
    both_grams(repaired)


def test_strict_modulus_and_failed_hypotheses():
    rows = walsh(16)
    assert repair_modular_rows(rows, [1, 3, 4], 8) == (rows, 0)
    with pytest.raises(ValueError, match="twice"):
        repair_modular_rows(rows, range(5), 8)
    changed = (rows[0] ^ 1,) + rows[1:]
    with pytest.raises(ValueError, match="dot product"):
        repair_modular_rows(changed, [0], 8)
