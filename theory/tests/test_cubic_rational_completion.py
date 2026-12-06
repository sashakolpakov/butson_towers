"""A rational norm representative on two eigenvalues, tested in physical signs."""

import sympy as sp


def test_quaternion_completion_keeps_wings_and_both_grams():
    def right(a, b, c, d):
        return sp.Matrix([[a, b, c, d], [-b, a, -d, c],
                          [-c, d, a, -b], [-d, -c, b, a]])

    def left(a, b, c, d):
        return sp.Matrix([[a, b, c, d], [-b, a, d, -c],
                          [-c, -d, a, b], [-d, c, -b, a]])

    t, g, ell, n = 3, 8, 4, 28
    wing = right(1, 1, 1, 1).col_join(right(1, -1, -1, 1))
    assert wing.T * wing == g * sp.eye(ell)
    projector = wing * wing.T / g
    assert projector * projector == projector
    # n-TX takes values 28 and 4 at the two eigenvalues 0 and 8.
    # Interpolate quaternion values of the respective norms at these roots.
    at_zero = left(2, 2, 2, 4)
    at_eight = left(sp.Rational(2, 3), sp.Rational(4, 3), sp.Rational(4, 3), 0)
    constant = (sp.diag(at_zero, at_zero) * (sp.eye(g) - projector)
                + sp.diag(at_eight, at_eight) * projector)
    assert constant * wing == wing * at_eight
    assert constant.T * wing == wing * at_eight.T
    for gram in (constant * constant.T, constant.T * constant):
        assert gram == n * sp.eye(g) - t * wing * wing.T
    corner = -at_eight.T
    assert corner != -at_eight and corner[0, 0].q == 3

    conference = sp.zeros(g)
    for x in range(7):
        conference[0, x + 1], conference[x + 1, 0] = 1, -1
        for y in range(7):
            if x != y:
                conference[x + 1, y + 1] = 1 if (y - x) % 7 in {1, 2, 4} else -1
    core = sp.Matrix([[-1, 1, -1], [1, -1, -1], [-1, -1, 1]])
    native = (sp.kronecker_product(conference, core)
              + sp.kronecker_product(sp.eye(g), sp.ones(t)))
    old_constant = t * sp.eye(g) - conference
    lift = native + sp.kronecker_product(constant - old_constant, sp.ones(t) / t)
    right_wing = sp.kronecker_product(wing, sp.ones(t, 1))
    assert set(right_wing) == {-1, 1}
    square = lift.row_join(right_wing).col_join(right_wing.T.row_join(corner))
    assert square * square.T == n * sp.eye(n)
    assert square.T * square == n * sp.eye(n)
    assert any(value.q != 1 for value in lift)
    difference = lift - native
    for delta in (difference, difference.T):
        for i in range(t * g):
            assert delta.row(i).dot(delta.row(i)) <= sp.Rational(4 * (n - t * ell), t)
    # The (0,1) native tile initially contains both signs. A nonzero
    # constant perturbation spoils the entry alphabet but keeps contrasts.
    for i in range(g):
        for j in range(g):
            tile = lift[t*i:t*(i+1), t*j:t*(j+1)]
            old_tile = native[t*i:t*(i+1), t*j:t*(j+1)]
            shift = (constant[i, j] - old_constant[i, j]) / t
            assert tile - old_tile == shift * sp.ones(t)
            if set(old_tile) == {-1, 1} and shift:
                assert not set(tile) <= {-1, 1}
    assert constant[0, 1] != old_constant[0, 1]
