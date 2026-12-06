import pytest
from sympy import Matrix, diag, eye, kronecker_product, ones, zeros


def symmetric_panel_with_clean_rows():
    masks = [0x1E, 0x55, 0x87, 0x99, 0x7B, 0x30, 0x12, 0x0C]
    local = Matrix([[2*((row >> j) & 1)-1 for j in range(8)] for row in masks])
    first = [1, 1, 1, 1, 1, -1, 1, -1]
    second = [1, 1, -1, -1, 1, -1, -1, 1]
    walsh = Matrix([[1, 1], [1, -1]])
    outer = kronecker_product(walsh, walsh)
    bent = Matrix([1, 1, 1, -1])
    assert outer*bent == 2*bent
    gauge = diag(*(kronecker_product(bent, Matrix(first))))
    words = Matrix([first, second]).T
    z = gauge * kronecker_product(outer, local) * gauge
    b = gauge * kronecker_product(bent, words)
    w = 4*walsh
    assert z*b == b*w and w*w == 32*eye(2)
    assert b[:, 0] == ones(32, 1)
    return z, b, w


@pytest.mark.parametrize(("frozen", "new"), [([], 0), ([1], 2), ([1, 9], 4), ([1, 9, 11], 7)])
def test_rank_correction_with_growing_frozen_border(frozen, new):
    z, b, w = symmetric_panel_with_clean_rows()
    n = z.rows
    border = [*frozen, new]
    keep = [i for i in range(n) if i not in border]
    defect = z*z-n*eye(n)
    assert all(defect[:, i] == zeros(n, 1) for i in frozen)
    assert defect[:, new] != zeros(n, 1) and defect[border, new] == zeros(len(border), 1)
    basis = b.row_join(z[:, frozen])
    u = basis[keep, :]
    v = z[keep, new]
    r = defect[keep, new]
    assert u.T*r == zeros(u.cols, 1)
    p = v-u*(u.T*u).inv()*u.T*v
    eta = p/(p.dot(p))
    assert u.T*eta == zeros(u.cols, 1) and v.dot(eta) == 1
    delta = -r*eta.T-eta*r.T+v.dot(r)*eta*eta.T
    adjusted = Matrix(z)
    for a, i in enumerate(keep):
        for c, j in enumerate(keep):
            adjusted[i, j] += delta[a, c]
    assert adjusted == adjusted.T and adjusted*b == b*w
    assert adjusted[:, border] == z[:, border]
    assert (adjusted*adjusted-n*eye(n))[:, border] == zeros(n, len(border))
    interior_types = u.row_join(v)
    projector = interior_types*(interior_types.T*interior_types).inv()*interior_types.T
    bulk = (eye(len(keep))-projector)*z[keep, keep]*(eye(len(keep))-projector)
    assert bulk*interior_types == zeros(len(keep), interior_types.cols)
    old = (ones(len(keep), len(keep))-z[keep, keep])*interior_types/2
    target = (ones(len(keep), len(keep))-adjusted[keep, keep])*interior_types/2
    assert target[:, :-1] == old[:, :-1] and target[:, -1]-old[:, -1] == r/2
    for row in range(len(keep)):
        assert all((target[row,j]-target[row,0]) % 2 == 0 for j in range(interior_types.cols))
