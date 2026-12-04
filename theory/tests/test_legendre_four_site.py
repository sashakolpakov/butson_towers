from collections import Counter

import pytest

from search.code.quotient_campaign_native.finitefield_helpers import Field
from theory.code.legendre_four_site import correlations, recolor


def check_character_move(add, positives, lags, x, d, ell, unit):
    word = [(0, 1 if j in positives else -1) for j in range(len(add))]
    s = lags[0]
    moved = recolor(add, word, lags, x=x, s=s, d=d, ell=ell, unit=unit)
    inverse = [row.index(0) for row in add]
    both_directions = (*lags, *(inverse[t] for t in lags))
    original = correlations(add, word, both_directions)
    final = correlations(add, moved, both_directions)
    # These fields have size 3 mod 4; the real character word has
    # unmodified autocorrelation -1 at every nonzero lag.
    assert all(value == -1 for value in original.values())
    for t in both_directions:
        assert final[t] - original[t] == (unit if t in (s, inverse[s]) else 0)

    totals = Counter()
    for axis, sign in moved:
        totals[axis] += sign
    assert dict(totals) == {0: 1, 1: 0, 2: 0}
    assert [sign for _, sign in moved] == [sign for _, sign in word]
    reflected = {j for j, (axis, _) in enumerate(moved) if axis == 2}
    assert reflected == {add[d][inverse[j]] for j in reflected}
    assert len(reflected) == 2


@pytest.mark.parametrize("q,lags,x,d,ell,unit", [
    (127, (1, 5), 36, 51, 111, +1),
    (127, (1, 5), 36, 64, 105, -1),
    (27, (1,), 6, 17, 17, +1),
    (27, (1,), 6, 25, 13, -1),
])
def test_literal_prime_and_cubic_character_words(q, lags, x, d, ell, unit):
    field = Field(q)
    check_character_move(field.add.tolist(), field.squares | {0}, lags,
                         x, d, ell, unit)


@pytest.fixture(scope="module")
def field_243():
    # Base-three digits encode coefficients in increasing powers of z.
    # FLINT supplies the field operations and tests squares independently.
    flint = pytest.importorskip("flint")
    modulus = flint.fmpz_mod_poly_ctx(3)([1, 2, 0, 0, 0, 1])
    field = flint.fq_default_ctx(modulus=modulus)
    values = [field([(j // 3**i) % 3 for i in range(5)]) for j in range(243)]
    indices = {value: j for j, value in enumerate(values)}
    add = [[indices[a + b] for b in values] for a in values]
    positives = {j for j, value in enumerate(values) if j == 0 or value.is_square()}
    return add, positives


@pytest.mark.parametrize("d,ell,unit", [(21, 35, +1), (57, 5, -1)])
def test_two_independent_characteristic_three_lags(field_243, d, ell, unit):
    add, positives = field_243
    check_character_move(add, positives, (1, 3), 9, d, ell, unit)


def test_negative_unit_checks_the_exterior_neighbour():
    field = Field(127)
    word = [(0, 1 if j == 0 or j in field.squares else -1) for j in range(127)]
    word[64 - 36] = (0, 1)
    with pytest.raises(ValueError, match="exterior neighbour"):
        recolor(field.add.tolist(), word, (1, 5), x=36, s=1, d=64, ell=105, unit=-1)
