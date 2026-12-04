import numpy as np
import pytest
from sympy import Matrix

from search.code.dyadic_partial_lift import sylvester
from theory.code.theta_bordered_moments import gaussian_sign_border, replay, transfer_gram


@pytest.mark.parametrize("h,gap,expected_values,draws,energies", [
    (16, 1, (8,), 3, (115712, 1368064)),
    (16, 3, (8, 28, 32), 6, (266240, 2894848)),
    (64, 1, (136,), 1, (1580032, 19447808)),
    (64, 3, (136, 84, 72), 7, (3433472, 35212288)),
])
def test_seeded_symmetric_border_and_both_direct_grams(h, gap, expected_values, draws, energies):
    source = sylvester(h)
    core, values, attempts = gaussian_sign_border(source, gap, seed=19)
    assert (values, attempts) == (expected_values, draws)
    assert np.array_equal(core.T, core)
    assert (np.diag(core) == 1).all()
    offdiagonal = ~np.eye(h, dtype=bool)
    assert np.array_equal(core[:h, :h][offdiagonal], source[offdiagonal])
    columns = core[:h, h:]
    assert np.array_equal(np.diag(columns.T @ source @ columns), values)
    assert all(v > 0 and 144*v**2 >= h**3 for v in values)
    assert np.all(core[h:, h:] == 1)
    for size, energy in zip((4, 8), energies):
        frame, factor = transfer_gram(core, size)
        expected = size * np.kron(factor, np.eye(size, dtype=np.int64))
        for gram in (frame @ frame.T, frame.T @ frame):
            defect = gram - len(frame)*np.eye(len(frame), dtype=np.int64)
            assert np.array_equal(gram, expected)
            assert int(np.sum(defect**2)) == energy
            assert np.all(defect % 8 == 0)


def test_determinant_from_fourfold_integer_gram():
    source = sylvester(16)
    core, _, _ = gaussian_sign_border(source, 1, seed=19)
    frame, factor = transfer_gram(core, 4)
    # Eliminate the actual order-68 sign matrix independently of its order-17 factor.
    determinant = int(Matrix(frame.tolist()).det(method="domain-ge"))
    value = 4**len(frame) * int(Matrix(factor.tolist()).det(method="bareiss"))**4
    summary = replay(source, 1, seed=19, include_factors=True)["transfers"][0]
    assert determinant != 0
    assert determinant**2 == value == int(summary["determinant_squared"])
    assert summary["reduced_gram_factor"] == factor.tolist()


def test_draw_cap_and_unbordered_case():
    source = sylvester(16)
    with pytest.raises(RuntimeError, match="accepted 0 of 1 columns in 2 draws"):
        gaussian_sign_border(source, 1, seed=19, max_draws=2)
    core, values, draws = gaussian_sign_border(source, 0, max_draws=0)
    assert values == () and draws == 0
    assert all(np.diag(core) == 1)
    with pytest.raises(ValueError, match="odd core"):
        transfer_gram(core, 4)
    assert [r["block_order"] for r in replay(source, 0)["transfers"]] == [8]


@pytest.mark.parametrize("source,gap", [
    ([[1, 1], [1, 1]], 1),
    ([[1, -1], [1, 1]], 1),
    ([[0]], 1),
    ([[1]], -1),
])
def test_invalid_border_input(source, gap):
    with pytest.raises(ValueError):
        gaussian_sign_border(source, gap)
