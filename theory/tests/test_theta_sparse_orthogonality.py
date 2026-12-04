import numpy as np
import pytest

from theory.code.theta_sparse_orthogonality import sparse_control


@pytest.mark.parametrize("bits,count", [(0, 1188), (1, 3083)])
def test_symmetric_paired_box_source(bits, count):
    x, bad = sparse_control(hash_bits=bits)
    n = 44 + 32*(1 << bits)
    assert bad == count
    assert np.array_equal(x, x.T)
    assert np.all(x[43] == 1)
    assert set(np.unique(x)) == {-1, 1}
    for product in (x @ x.T, x.T @ x):
        assert np.array_equal(np.diag(product), np.full(n, n))
        upper = product[np.triu_indices(n, 1)]
        assert np.count_nonzero(upper) == count
        assert np.all(upper % 8 == 0)
    main = x[:44, :44]
    assert np.array_equal(main @ main.T, 44*np.eye(44, dtype=int))


@pytest.mark.parametrize("parameters,count", [
    ((17, 32, 8, 8), 2491),
    ((41, 128, 24, 8), 23038),
])
def test_symmetric_skew_paley_block(parameters, count):
    from theory.code.theta_symmetric_sparse_block import symmetric_block_control

    x, split = symmetric_block_control(*parameters)
    n = len(x)
    k, s = parameters[2:]
    assert np.all(x[0] == 1)
    assert np.array_equal(x, x.T)
    assert set(np.unique(x)) == {-1, 1}
    for gram in (x @ x.T, x.T @ x):
        assert np.all(np.diag(gram) == n)
        assert np.all(gram[:split, split:] == 0)
        different = np.arange(split)[:, None] % k != np.arange(split)[None, :] % k
        assert np.all(gram[:split, :split][different] == 0)
        dots = gram[np.triu_indices(n, 1)]
        assert np.all(dots % 8 == 0)
        assert np.count_nonzero(dots) == count
        assert np.max(np.abs(dots)) == n-4
        assert count <= k*s*(s-1)//2+(n-split)*(n-split-1)//2


def test_symmetric_four_sign_correction():
    from theory.code.theta_symmetric_sparse_block import corrected_block_control

    x, split = corrected_block_control((17, 29, 37), 24, 24, seed=0)
    assert np.array_equal(x, x.T)
    assert np.all(x[0] == 1)
    assert np.all(np.abs(x) == 1)
    n = len(x)
    assert (n, split) == (748, 576)
    gram = x @ x.T
    dots = gram[np.triu_indices(n, 1)]
    assert np.all(np.diag(gram) == n)
    assert np.all(dots % 8 == 0)
    assert np.count_nonzero(dots) == 28770
    assert np.max(np.abs(dots)) == 600
    stable = np.arange(split) % 24 != 0
    assert np.all(gram[:split, split:][stable] == 0)
