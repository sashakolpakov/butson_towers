import pytest
from sympy import Matrix, diag, eye

from theory.code.theta_schur_completion import _common_eigenlines, complete_schur_rows


def walsh_rows(n):
    return [tuple((-1) ** ((i & j).bit_count() % 2) for j in range(n)) for i in range(n)]


@pytest.mark.parametrize("missing", [(2,), (0, 1, 2, 4, 8)])
def test_extracts_every_missing_line_and_keeps_retained_rows(missing):
    full = walsh_rows(16)
    # Switch signs on both axes, then place a nonbase column first.
    columns = [3, 1, 2, 0, *range(4, 16)]
    full = [
        tuple((-1) ** (i % 3 + j % 2) * row[j] for j in columns)
        for i, row in enumerate(full)
    ]
    retained = [row for i, row in enumerate(full) if i not in missing][::-1]
    result = complete_schur_rows(retained)
    expected = sorted(tuple(full[i][0] * value for value in full[i]) for i in missing)
    assert result == Matrix(retained + expected)
    assert result * result.T == 16 * eye(16)


def test_inconclusive_on_a_completable_prefix_with_colliding_pair_products():
    full = walsh_rows(8)
    # Missing labels 0,1,2,3 have 0 xor 1 = 2 xor 3.
    assert complete_schur_rows(full[4:]) is None


def test_noncommuting_operators_are_inconclusive():
    actions = [eye(3), diag(1, 0, 0), Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])]
    assert _common_eigenlines(actions) is None


@pytest.mark.parametrize(("rows", "message"), [
    ([], "between"),
    (None, "rectangular"),
    ([[1, 1, 1, 1], [1]], "rectangular"),
    ([[1, 1]], "width"),
    (walsh_rows(4), "between"),
    ([[1, -1, 0, 1]], "exact signs"),
    ([[1.0, -1, 1, 1]], "exact signs"),
    ([[1, 1, 1, 1], [1, 1, 1, -1]], "orthogonal"),
])
def test_rejects_invalid_prefixes(rows, message):
    with pytest.raises(ValueError, match=message):
        complete_schur_rows(rows)
