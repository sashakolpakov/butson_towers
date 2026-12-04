import pytest
from sympy import Matrix, Rational, eye, ones

from theory.code.odd_pivot_completion import OddPivotCompletion, UnextendibleRows


def paley_twelve():
    masks = [1477, 907, 1814, 1581, 1115, 183, 366, 732, 1464, 881, 1762, 0]
    return Matrix([[1 - 2 * ((x >> j) & 1) for j in range(12)] for x in masks])


def test_dependent_prefix_has_no_further_orthogonal_sign_row():
    rows = Matrix([[(-1) ** ((i & j).bit_count() % 2) for j in range(12)] for i in range(4)])
    assert rows * rows.T == 12 * eye(4)
    with pytest.raises(UnextendibleRows, match="even one further"):
        OddPivotCompletion(rows)
    for mask in range(1 << 11):  # last sign fixed positive by a row sign change
        if mask.bit_count() == 6:
            assert any((mask ^ known).bit_count() != 6 for known in (0xaaa, 0xccc, 0x666))


def test_two_factors_of_one_gram_have_different_integrality():
    h = paley_twelve()
    retained = h[[11, 6, 7, 8, 9, 10], :]
    source = OddPivotCompletion(retained, pivot_columns=(0, 1, 2, 5, 6, 10))
    assert source.pivot_determinant == 3
    assert source.possible_denominator_primes == (3,)
    true = h[:6, :]
    changed = (eye(6) - ones(6) / 3) * true
    for matrix, ordinary in [(true, True), (changed, False)]:
        r = matrix[:, source.retained_columns]
        assert set(r) == {-1, 1}
        assert r.T * r == source.gram
        assert source.is_ordinary(r) is ordinary
        assert source.missing_block(r) == matrix[:, source.pivot_columns]
        full = source.recover(r)
        assert full == retained.col_join(matrix)
        assert full.T * full == full * full.T == 12 * eye(12)
    d = source.missing_block(changed[:, source.retained_columns])
    assert d[0, 0] == Rational(1, 3)
    assert d[2, 0] == Rational(7, 3)
    z = 3 * d
    c = retained[:, source.pivot_columns]
    assert any(x % 3 for x in z)
    for zero_mod_three in (z * c.T, z * z.T, z.T * z, z.T * changed[:, source.retained_columns]):
        assert all(x % 3 == 0 for x in zero_mod_three)


def test_anisotropic_kernel_removes_a_divisor_of_the_pivot():
    h = paley_twelve()
    source = OddPivotCompletion(h[[11, 0, 1, 2, 3], :], pivot_columns=(0, 1, 2, 5, 6))
    assert source.pivot_determinant == 3
    assert source.possible_denominator_primes == ()
    r = h[4:11, source.retained_columns]
    assert source.is_ordinary(r)
    assert set(source.recover(r)) == {-1, 1}


@pytest.mark.parametrize("t", [1, 3, 6, 10])
def test_automatic_pivots_restore_original_order_and_signs(t):
    h = paley_twelve()[[11, *range(11)], :]
    columns = [(-1) ** (j // 2) for j in range(12)]
    original = Matrix(t, 12, lambda i, j: (-1) ** i * h[i, j] * columns[j])
    source = OddPivotCompletion(original)
    assert len(source.pivot_columns) == t and 11 not in source.pivot_columns
    assert source.pivot_determinant % 2
    r = h[t:, source.retained_columns]
    assert source.is_ordinary(r)
    full = source.recover(r)
    assert full[:t, :] == original
    assert full[t:, :] == Matrix(12-t, 12, lambda i, j: h[i+t, j] * columns[j])
    assert full * full.T == 12 * eye(12)


def test_rejects_wrong_inputs_before_completion():
    h = paley_twelve()
    rows = h[[11, 6, 7, 8, 9, 10], :]
    with pytest.raises(ValueError, match="last column"):
        OddPivotCompletion(rows, pivot_columns=[0, 1, 2, 3, 4, 11])
    with pytest.raises(ValueError, match="odd determinant"):
        OddPivotCompletion(rows, pivot_columns=[0, 1, 2, 3, 5, 7])
    with pytest.raises(ValueError, match="column Gram"):
        OddPivotCompletion(rows).recover(ones(6))
    with pytest.raises(ValueError, match="orthogonal"):
        OddPivotCompletion(ones(2, 12))
