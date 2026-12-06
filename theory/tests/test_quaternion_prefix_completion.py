from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternion_bridge_exact import hamilton, qconj
from theory.code.quaternion_prefix_completion import complete_three_rows, complete_two_rows


# A quaternion is stored as its four doubled coordinates.
HALF_UNITS = np.array(list(product((-1, 1), repeat=4)))


def multiply(x, y):
    raw = np.array(hamilton(x, y))
    assert not (raw % 2).any()
    return raw // 2


def matrix_product(a, b):
    return np.array([[sum(multiply(x, y) for x, y in zip(row, col))
                      for col in b.swapaxes(0, 1)] for row in a])


def adjoint(a):
    return a.swapaxes(0, 1) * np.array([1, -1, -1, -1])


def identity(m):
    return np.eye(m, dtype=int)[:, :, None] * np.array([2, 0, 0, 0])


def mod_two(x):
    # Two representatives in doubled coordinates differ by an element of 4O.
    return min(tuple(x % 4), tuple((x + 2) % 4))


def residue(x):
    # 0,1,2,3 encode 0,1,omega,omega+1.
    half = x[0] % 2
    return 2 * half + sum((x - half) // 2) % 2


def field_product(a, b):
    raw = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return raw ^ 7 if raw & 4 else raw


def williamson_seven():
    words = np.array([[1, -1, -1, -1, -1, -1, -1],
                      [1, -1, -1, 1, 1, -1, -1],
                      [1, -1, 1, -1, -1, 1, -1],
                      [1, 1, -1, -1, -1, -1, 1]])
    idx = np.arange(7)
    return words.T[(idx[None, :] - idx[:, None]) % 7]


def test_two_missing_rows_at_width_three_for_all_residue_words():
    representatives = np.array([[1, 1, 1, 1], [1, -1, -1, -1]])
    for bits in product((0, 1), repeat=3):
        prefix = representatives[list(bits)][None]
        result = complete_two_rows(prefix)
        if len(set(bits)) == 1:
            assert result is None
        else:
            assert np.array_equal(result[:1], prefix)
            assert np.array_equal(matrix_product(result, adjoint(result)), 3 * identity(3))
            assert np.array_equal(matrix_product(adjoint(result), result), 3 * identity(3))


def test_two_missing_rows_after_independent_row_and_column_unit_changes():
    full = williamson_seven()
    axes = 2 * np.eye(4, dtype=int)
    for i in range(7):
        for j in range(7):
            full[i, j] = multiply(multiply(axes[i % 4], full[i, j]), axes[(3*j) % 4])
    for i, j in zip(*np.triu_indices(7, k=1)):
        prefix = np.delete(full, [i, j], axis=0)
        result = complete_two_rows(prefix)
        assert np.array_equal(result[:5], prefix)
        assert np.all(abs(result) == 1)
        assert np.array_equal(matrix_product(result, adjoint(result)), 7 * identity(7))
        assert np.array_equal(matrix_product(adjoint(result), result), 7 * identity(7))


def test_three_missing_rows_after_column_permutation_and_unit_changes():
    full = williamson_seven()[:, [3, 6, 4, 2, 0, 5, 1]].copy()
    axes = 2 * np.eye(4, dtype=int)
    for i, j in product(range(7), repeat=2):
        full[i, j] = multiply(multiply(axes[i % 4], full[i, j]), axes[j % 4])
    for omitted in combinations(range(7), 3):
        prefix = np.delete(full, omitted, axis=0)
        result = complete_three_rows(prefix)
        assert result is not None
        assert np.array_equal(result[:4], prefix)
        assert np.all(abs(result) == 1)
        assert np.array_equal(matrix_product(result, adjoint(result)), 7 * identity(7))
        assert np.array_equal(matrix_product(adjoint(result), result), 7 * identity(7))


def test_three_switched_columns_give_a_maximal_prefix():
    full = williamson_seven()
    phase = next(u for u in HALF_UNITS if residue(u) == residue(full[0, 1]))
    for i, j in product(range(7), range(3)):
        full[i, j] = multiply(full[i, j], phase)
    missing, prefix = full[:3], full[3:]
    assert np.all(abs(prefix) == 1)
    assert np.array_equal(matrix_product(full, adjoint(full)), 7 * identity(7))
    assert all({residue(x) for x in row} == {1, 2, 3} for row in missing)

    # The first three columns generate a lattice of index 15². Their
    # quaternion Gram has diagonal 3, two adjacent entries of norm 2
    # and a zero corner, hence determinant 27 - 3(2 + 2) = 15.
    gram = matrix_product(adjoint(missing[:, :3]), missing[:, :3])
    assert np.array_equal(gram[np.arange(3), np.arange(3)], [[6, 0, 0, 0]] * 3)
    assert not gram[0, 2].any()
    assert gram[0, 1] @ gram[0, 1] == gram[1, 2] @ gram[1, 2] == 8
    # All columns together span a lattice containing 7 O³. Coprimality
    # forces equality with O³, so a missing half-unit row would be a
    # unit multiple of one of the three rows using all three colours.
    assert complete_three_rows(prefix) is None


def test_three_row_completion_rejects_malformed_prefixes():
    with pytest.raises(ValueError, match="four doubled coordinates"):
        complete_three_rows(np.ones((2, 5)))
    for shape in ((1, 3, 4), (3, 6, 4), (3, 5, 4)):
        with pytest.raises(ValueError, match="m-3 rows at odd width"):
            complete_three_rows(np.ones(shape))
    with pytest.raises(ValueError, match="must be signs"):
        complete_three_rows(np.zeros((2, 5, 4)))
    with pytest.raises(ValueError, match="must be orthogonal"):
        complete_three_rows(np.ones((2, 5, 4)))


def test_all_orientations_of_last_row():
    full = williamson_seven()
    m = len(full)
    assert np.array_equal(matrix_product(full, adjoint(full)), m * identity(m))
    for i in range(m):
        prefix = np.delete(full, i, axis=0)
        k = m * identity(m) - matrix_product(adjoint(prefix), prefix)
        completions = []
        for unit in HALF_UNITS:
            row = np.array([multiply(unit, v) for v in k[0]])
            if (abs(row) == 1).all():
                assert not matrix_product(prefix, adjoint(row[None, :])).any()
                completions.append(row)
        assert len(completions) == 8
        prescribed = [mod_two(x) for x in full[i]]
        assert sum([mod_two(x) for x in row] == prescribed for row in completions) == 2


def test_planted_two_bank_prefix_extends_over_the_residue_field():
    words = np.array([[1, -1, -1], [1, -1, -1], [1, -1, -1], [1, 1, 1]])
    idx = np.arange(3)
    donor = words.T[(idx[None, :] - idx[:, None]) % 3]
    row_parity = sum(residue(x) - 2 for x in donor[0]) % 2
    phase = next(x for x in HALF_UNITS if residue(x) - 2 == 1 - row_parity)
    h2 = np.array([[1, 1], [1, -1]])
    second = np.kron(h2, h2)[:3, :, None] * phase
    joined = np.concatenate((donor, second), axis=1)
    assert np.array_equal(matrix_product(joined, adjoint(joined)), 7 * identity(3))
    prefix = []
    for row in joined:
        bits = [(residue(x) - 2) ^ (1 - row_parity) for x in row]
        assert not any(bits[3:])
        prefix.append(sum(bit << j for j, bit in enumerate(bits)))

    def extend(rows):
        if len(rows) == 7:
            return rows
        for v in range(128):
            if v.bit_count() % 2 and all((w & v).bit_count() % 2 == 0 for w in rows):
                full = extend(rows + [v])
                if full:
                    return full
        return None

    basis = extend(prefix)
    assert basis
    array = [[2 + (((w >> j) & 1) ^ (1 - row_parity)) for j in range(7)]
             for w in basis]
    for i, row in enumerate(array):
        for k, other in enumerate(array):
            score = 0
            for a, b in zip(row, other):
                score ^= field_product(a, field_product(b, b))
            assert score == int(i == k)


def test_global_lift_with_three_planted_rows_and_next_sign_equations():
    full = williamson_seven()
    m, planted = len(full), 3
    rng = np.random.default_rng(912)
    trial = full.copy()
    for i in range(planted, m):
        for j in range(m):
            allowed = [u for u in HALF_UNITS if residue(u) == residue(full[i, j])]
            trial[i, j] = allowed[rng.integers(len(allowed))]
    error = matrix_product(trial, adjoint(trial)) - m * identity(m)
    assert any(mod_two(x) != (0, 0, 0, 0) for x in error.reshape(-1, 4))

    lower = np.zeros_like(error)
    rows, cols = np.tril_indices(m, k=-1)
    lower[rows, cols] = error[rows, cols]
    modified = trial + matrix_product(lower, trial)
    representatives = {mod_two(u): u for u in HALF_UNITS}
    lifted = trial.copy()
    for i in range(planted, m):
        for j in range(m):
            lifted[i, j] = representatives[mod_two(modified[i, j])]
    assert np.array_equal(lifted[:planted], full[:planted])
    for a in [lifted, adjoint(lifted)]:
        error = matrix_product(a, adjoint(a)) - m * identity(m)
        assert all(mod_two(x) == (0, 0, 0, 0) for x in error.reshape(-1, 4))

    bits = rng.integers(0, 2, size=(m, m))
    bits[:planted] = 0
    signed = lifted * (1 - 2 * bits[:, :, None])
    before = matrix_product(lifted, adjoint(lifted))
    after = matrix_product(signed, adjoint(signed))
    for i, k in zip(*np.triu_indices(m, k=1)):
        rhs = residue(before[i, k] // 2)
        for j in range(m):
            if bits[i, j] != bits[k, j]:
                rhs ^= field_product(residue(lifted[i, j]),
                                     residue(np.array(qconj(lifted[k, j]))))
        assert residue(after[i, k] // 2) == rhs
