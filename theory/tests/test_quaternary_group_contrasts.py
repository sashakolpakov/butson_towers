"""Exact checks for rank-one physical contrasts in the scalar-group construction."""

from itertools import product

import numpy as np
import sympy as sp

from theory.code.quaternary_group_assignments import assign_grouped_rows
from theory.tests.test_quaternary_group_assignments import compressed_bulk_heads, gram
from theory.tests.test_quaternary_scalar_group_frames import (
    H2, LEFT, design, pairs, paley_quaternion_blocks, scalar_bulk,
)
from theory.tests.test_quaternion_scalar_group_extra_row import (
    extra_orbit, fine_design, group_matrix, oriented_bulk_at_group_orbits,
    oriented_quartets, spatial_matrices,
)


def contrast_factors(weights):
    (u, _, w), pairing = design(weights)
    first, partner, signs = np.asarray(list(pairs(pairing))).T
    _, spatial = spatial_matrices(3)

    def in_complex_basis(matrix):
        return (sp.Matrix(matrix[np.ix_(first, first)])
                + sp.I*sp.Matrix(matrix[np.ix_(partner, first)] * signs[:, None]))

    return (sp.kronecker_product(in_complex_basis(u), sp.Matrix(spatial)),
            sp.kronecker_product(in_complex_basis(w), sp.eye(4)))


def rank(matrix):
    return matrix.expand().to_DM().convert_to(sp.QQ_I).rank()


def comparison_map(a, w, core, direction):
    """a, w already restrict to the occupied output rows, with columns intact."""
    return sp.kronecker_product(a, core*direction) - 2*sp.kronecker_product(w, direction)


def test_square_core_rank_and_a_flat_row_with_constant_groups():
    a, w = contrast_factors((3, 0, 1))
    core = sp.Matrix(np.kron(H2, H2)[1:, 1:])
    occupation = 2
    plus, minus = sp.Matrix([1, 1, -2]), sp.Matrix([1, -1, 0])
    assert core*plus == 2*plus and core*minus == -2*minus
    for eigenvalue, direction in ((2, plus), (-2, minus)):
        full = eigenvalue*a - 2*w
        assert (full*full.H).expand() == 52*sp.eye(8)
        restricted = full[:occupation, :]
        test = comparison_map(a[:occupation, :], w[:occupation, :], core, direction)
        assert rank(restricted) == rank(test) == rank(restricted.col_join(test)) == 2
    mixed = plus + sp.I*minus
    both = a[:occupation, :].col_join(w[:occupation, :])
    test = comparison_map(a[:occupation, :], w[:occupation, :], core, mixed)
    assert rank(both) == rank(test) == rank(both.col_join(test)) == 4

    # The exceptional eigenbranch really occurs for an entire flat row.
    amplitude = sp.Matrix([1, 0, 0, 0, 1, -1, 1, 0])
    assert a[:occupation, :]*amplitude == w[:occupation, :]*amplitude == sp.Matrix([-sp.I, sp.I])
    bulk, pairing, ell, _ = scalar_bulk((3, 0, 1))
    heads = compressed_bulk_heads(bulk, pairing, ell)
    donor = np.array([[0, 0], [0, 2]])  # H_2 in fourth-root exponents
    native = assign_grouped_rows(heads, donor, [0, 1])
    # Store the column tested by the bulk. Its conjugate transpose is the extra row.
    word = np.zeros((8, 3), dtype=int)
    word[7] = 1
    word[[0, 4, 5, 6]] = [[0, 0, 2], [0, 0, 2], [2, 2, 0], [0, 0, 2]]
    extra = -np.r_[word.ravel(), 1, 0] % 4
    real, imag = gram(np.vstack((native, extra)), np.vstack((native, extra)))
    np.testing.assert_array_equal(real, 26*np.eye(7, dtype=int))
    assert not imag.any()


def test_nonsquare_core_has_the_same_comparison_kernel_for_every_direction_checked():
    a, w = contrast_factors((15, 0, 1))
    _, symmetric = spatial_matrices(11)
    if symmetric[0, 0] < 0:
        symmetric = -symmetric
    symmetric *= np.outer(symmetric[0], symmetric[0])
    core = sp.Matrix(symmetric[1:, 1:])
    assert core.T == core and core**2 == 12*sp.eye(11) - sp.ones(11)

    a, w = a[:6, :], w[:6, :]
    both = a.col_join(w)
    assert (a.cols, rank(both)) == (32, 12)
    # The 20-dimensional common kernel contains a two-site flat amplitude
    # difference. Any one physical word can occupy these two input groups.
    amplitude = sp.zeros(32, 1)
    amplitude[16], amplitude[24] = 1, -1
    assert both*amplitude == sp.zeros(12, 1)
    sample_directions = []
    for raw in ([1, -1] + [1]*9, [1, sp.I, -1, -sp.I] + [1]*7):
        direction = 11*sp.Matrix(raw) - sum(raw)*sp.ones(11, 1)
        assert rank(direction.row_join(core*direction)) == 2
        test = comparison_map(a, w, core, direction)
        assert rank(test) == rank(both.col_join(test)) == 12
        sample_directions.append(direction)

    # One invariant plane (u, Su), and a third direction outside the plane.
    # Each invariant coordinate contributes K-r amplitudes; the third
    # contributes only the common-kernel nullity. Check the entire map.
    u, v = sample_directions
    r = 2
    invariant = u.row_join(core*u)
    mixed = invariant.row_join(v)
    common_nullity = a.cols - rank(a[:r, :].col_join(w[:r, :]))
    for physical_space, intersection in ((invariant, 2), (mixed, 2)):
        p = physical_space.cols
        assert 2*p - rank(physical_space.row_join(core*physical_space)) == intersection
        maps = [comparison_map(a[:r, :], w[:r, :], core, column)
                for column in physical_space.columnspace()]
        operator = sp.Matrix.hstack(*maps)
        assert operator.cols - rank(operator) == intersection*(a.cols - r) + (p - intersection)*common_nullity


def test_no_common_nonconstant_fourth_root_pattern_reaches_even_one_whole_packet():
    a, w = contrast_factors((3, 0, 1))
    core = np.kron(H2, H2)[1:, 1:]
    # Quotient by the two global phases. There are 4^7 amplitude words
    # and 15 nonconstant three-coordinate patterns to check at all 8 labels.
    exponents = np.indices((4,)*7).reshape(7, -1).T
    exponents = np.column_stack((np.zeros(len(exponents), dtype=int), exponents))
    real = np.array([1, 0, -1, 0], dtype=np.int16)
    imag = np.array([0, 1, 0, -1], dtype=np.int16)

    def apply(matrix):
        re = np.asarray(sp.re(matrix), dtype=np.int16)
        im = np.asarray(sp.im(matrix), dtype=np.int16)
        return (real[exponents] @ re.T - imag[exponents] @ im.T,
                real[exponents] @ im.T + imag[exponents] @ re.T)

    ar, ai = apply(a)
    wr, wi = apply(w)
    assert not np.any((ar + ai) % 2)
    assert np.all((wr + wi) % 2 == 1)
    for second, third in product(range(4), repeat=2):
        if second == third == 0:
            continue
        indices = [0, second, third]
        vr, vi = real[indices], imag[indices]
        sr, si = core @ vr, core @ vi
        passed = np.ones_like(ar, dtype=bool)
        for j in (1, 2):
            dsr, dsi = sr[j] - sr[0], si[j] - si[0]
            dvr, dvi = vr[j] - vr[0], vi[j] - vi[0]
            passed &= ar*dsr - ai*dsi == 2*(wr*dvr - wi*dvi)
            passed &= ai*dsr + ar*dsi == 2*(wi*dvr + wr*dvi)
        assert not passed.any(), indices


def test_full_donor_placement_can_force_an_invariant_contrast_space():
    # t=12, h=4, g=64 gives M=212 and a full Paley donor with 106 rows.
    # Keep all spatial positions except for 22 groups over position zero.
    # Evaluation at i=2 mod 5 is a ring map from the Gaussian integers.
    a, w = contrast_factors((63, 0, 1))
    q = a.cols
    unused = set(range(0, 4*22, 4))
    assigned = [i for i in range(q) if i not in unused]
    assert q == 128 and len(assigned) == 106
    equations = a[assigned, :].col_join(w[assigned, :])
    over_five = equations.subs(sp.I, 2).to_DM().convert_to(sp.GF(5))
    assert over_five.rank() == q


def test_two_independent_physical_selectors_keep_a_full_width_two_donor():
    a, w = contrast_factors((3, 0, 1))
    bulk, pairing, ell, _ = scalar_bulk((3, 0, 1))
    heads = compressed_bulk_heads(bulk, pairing, ell)
    native = assign_grouped_rows(heads, np.array([[0, 0], [0, 2]]), [0, 1])
    base = np.array([0, 0, 2, 0, 3, 0, 1, 3])
    gaussian = (1, sp.I, -1, -sp.I)
    trades = ((0, 3), (1, 2))
    for sites in trades:
        eta = sp.zeros(8, 1)
        for site in sites:
            eta[site] = gaussian[base[site]]
        assert a[:2, :]*eta == w[:2, :]*eta == sp.zeros(2, 1)

    variants = []
    for selectors in product(range(2), repeat=2*ell):
        word = np.repeat(base[:, None], ell, axis=1)
        for sites, mask in zip(trades, np.reshape(selectors, (2, ell))):
            word[list(sites)] ^= 2*mask
        variants.append(-np.r_[word.ravel(), 0, 1] % 4)
        if selectors == (1, 0, 0, 0, 1, 0):
            entries = sp.Matrix([[gaussian[exponent] for exponent in row] for row in word])
            assert rank(entries*(ell*sp.eye(ell) - sp.ones(ell))) == 2

    variants = np.stack(variants)
    assert len(np.unique(variants, axis=0)) == 64
    assert not np.any(gram(variants, native))
    np.testing.assert_array_equal(gram(native, native)[0], 26*np.eye(6, dtype=int))
    real, imag = gram(variants, variants)
    np.testing.assert_array_equal(np.diag(real), np.full(64, 26))
    assert np.min(real) == 2 and not imag.any()


def test_whole_quaternion_trades_at_each_individual_physical_index():
    # The order-404 marked-column fixture, with two of five quaternion donor rows.
    ell = 3
    u, v, w, fine = fine_design((7, 0, 9), 2)
    conf, spatial = spatial_matrices(3)
    groups = oriented_quartets(128)
    group = group_matrix(u, v, w, 4, conf, spatial)
    coarse = [-1, 1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1]
    y = np.repeat((np.array(coarse)[:, None]*fine).ravel(), 4)
    y[6] *= -1
    layout = [0, 14]
    occupied = (abs(groups[layout]) - 1).ravel()
    trades = ((4, 5), (16, 18))
    for orbit_pair in trades:
        touched = (abs(groups[list(orbit_pair)]) - 1).ravel()
        eta = np.zeros_like(y)
        eta[touched] = y[touched]
        for matrix in (np.kron(u, spatial), np.kron(w, np.eye(4, dtype=int)), group):
            assert not (matrix[occupied] @ eta).any()

    donor = paley_quaternion_blocks(19).reshape(5, 4, 20)[:2]
    z = donor[0, 0].copy()
    z[12] *= -1
    demand = -(group @ y)[occupied].reshape(2, 4)*np.sign(groups[layout])
    bulk, labels = oriented_bulk_at_group_orbits(u, v, w, conf, spatial, groups, layout)
    for i, row in enumerate(donor):
        unit = next(sign*left for sign in (1, -1) for left in LEFT
                    if np.array_equal(sign*left @ (row @ z), demand[i]))
        bulk[i] = unit.T @ bulk[i]
    suffix = np.repeat(donor[:, None], ell, axis=1)
    native = np.concatenate((bulk, suffix), axis=3).reshape(24, 404)
    np.testing.assert_array_equal(native @ native.T, 404*np.eye(24, dtype=int))
    base = extra_orbit(y, z, labels)
    first_rows = []
    for selectors in product(range(2), repeat=2*ell):
        mask = np.ones((32, ell), dtype=int)
        for orbits, toggles in zip(trades, np.reshape(selectors, (2, ell))):
            mask[list(orbits)] = 1 - 2*toggles
        # One physical selector controls a complete four-coordinate quaternion block.
        variant = base.copy()
        variant[:, :384] *= np.repeat(mask.ravel(), 4)
        np.testing.assert_array_equal(variant[:, 384:], base[:, 384:])
        assert not (native @ variant.T).any()
        np.testing.assert_array_equal(variant @ variant.T, 404*np.eye(4, dtype=int))
        first_rows.append(variant[0])
    assert len(np.unique(first_rows, axis=0)) == 64
