import pytest
from sympy import I, Matrix, Rational, conjugate, diag, eye

from theory.code.quaternary_column_pair_repair import repair_quaternary_column_pairs
from theory.tests.test_quaternary_panel_gluing import H10


def literal(rows):
    units = (1, I, -1, -I)
    return Matrix([[units[int(e)] for e in row] for row in rows])


def expanded(matrix):
    return matrix.applyfunc(lambda z: z.expand())


def test_forced_nonunit_columns_of_the_order_six_fixture_give_an_actual_square():
    omitted = literal(("00","02"))
    known = literal(("03","01","02","00"))
    given = literal(("3333","1320","3110","2201"))
    forced = expanded(-omitted.H.inv()*known.H*given)
    assert forced == Matrix([[0,1+I,-1,-1], [1+I,0,1,-1]])
    panel = forced.col_join(given)
    result = literal(repair_quaternary_column_pairs(panel))
    assert result[:,2:] == panel[:,2:]
    assert expanded(result*result.H) == expanded(panel*panel.H)
    square = omitted.col_join(known).row_join(result)
    assert expanded(square*square.H) == 6*eye(6)


def test_two_independent_inverse_turns_with_different_axes_and_permuted_columns():
    source = literal(H10)
    ids = (0,1,4,5)
    panel = source[:,list(ids)]
    turn = Matrix([[1+I,1-I], [1-I,1+I]])/2
    for j, phase in ((0,1),(2,I)):
        block = panel[:,j:j+2]*diag(1,conjugate(phase))
        panel[:,j:j+2] = expanded(block*turn.H*diag(1,phase))
    panel = panel[:,[0,2,3,1]]
    units = (1,I,-1,-I)
    assert sum(all(z in units for z in row) for row in panel.tolist()) == 6
    assert all(any(z not in units for z in column) for column in zip(*panel.tolist()))
    result = literal(repair_quaternary_column_pairs(panel))
    assert expanded(result*result.H) == expanded(panel*panel.H)
    left = source[:,[j for j in range(10) if j not in ids]]
    square = left.row_join(result)
    assert expanded(square.H*square) == 10*eye(10)


def test_incompatible_axes_nonintegral_entries_and_a_missing_partner():
    panel = Matrix([[0,1+I], [1+I,0], [1,1], [1,-1], [1,I], [1,-I]])
    assert repair_quaternary_column_pairs(panel) is None
    assert repair_quaternary_column_pairs(panel[:,0]) is None
    scalar = Rational(3,5) + I*Rational(4,5)
    assert repair_quaternary_column_pairs(Matrix([1,1,1,scalar])) is None
    panel[0,1] *= scalar
    assert repair_quaternary_column_pairs(panel) is None


def test_all_flat_panels_and_validation():
    panel = literal(("00","02","00","02"))
    assert repair_quaternary_column_pairs(panel) == ((0,0),(0,2),(0,0),(0,2))
    for value in (Matrix([[1.0]]), Matrix([[I.evalf()]])):
        with pytest.raises(ValueError,match="Gaussian rationals"):
            repair_quaternary_column_pairs(value)
    with pytest.raises(ValueError,match="half"):
        repair_quaternary_column_pairs(Matrix([[0,1+I],[1+I,0]]))
    with pytest.raises(ValueError,match="Gram"):
        repair_quaternary_column_pairs(Matrix([[1,1],[1,1]]))
