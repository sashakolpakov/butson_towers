"""Exact controls for the quaternion scalar-group extra row."""

from itertools import combinations, product

import numpy as np

from theory.tests.test_quaternary_scalar_group_frames import (
    H2, I2, K, LEFT, RIGHT_I, RIGHT_J, check_quaternion_blocks_and_gram,
    design, monomial, paired_coordinates, paley_quaternion_blocks, quaternion_quartets,
)


def oriented_quartets(size):
    identity = np.eye(size // 4, dtype=int)
    return quaternion_quartets(np.kron(RIGHT_I, identity), np.kron(RIGHT_J, identity))


def test_every_non_even_design_at_16_has_a_balanced_column():
    quartets = oriented_quartets(16)
    count = 0
    for a in range(17):
        for b in range(17 - a):
            weights = (a, b, 16 - a - b)
            if all(weight % 2 == 0 for weight in weights):
                continue
            sign_matrix = sum(design(weights)[0])
            oriented = sign_matrix[abs(quartets) - 1] * np.sign(quartets)[:, :, None]
            colors = np.prod(oriented, axis=1)
            assert (abs(colors) == 1).all()
            assert (colors.sum(axis=0) == 0).any(), weights
            count += 1
    assert count == 108


def spatial_matrices(prime):
    """The infinity line is first. The finite columns are indexed by the field."""
    points = np.array([(1, 0), *((k, 1) for k in range(prime))])
    a, b = points.T
    character = np.full(prime, -1, dtype=int)
    character[[k * k % prime for k in range(1, prime)]] = 1
    character[0] = 0
    conf = character[(np.outer(a, b) - np.outer(b, a)) % prime]
    reversal = monomial([-1, *(2 + (-k) % prime for k in range(prime))])
    spatial = (np.eye(prime + 1, dtype=int) + conf) @ reversal
    return conf, spatial


def fine_design(weights, f):
    u, v, w = design(weights)[0]
    step = np.array([[1, -1], [-1, -1]])
    fine_sign = np.array([1])
    while len(fine_sign) < f:
        u, v, w = (np.kron(w, K) + np.kron(u, step),
                   np.kron(v, step), np.kron(w, I2))
        fine_sign = np.kron(fine_sign, step[0])
    return u, v, w, fine_sign


def group_matrix(u, v, w, t, conf, spatial):
    eye = np.eye(len(conf), dtype=int)
    return (np.kron(-u + (t - 1)*v, spatial)
            + np.kron(w, (t - 3)*eye + (t - 1)*conf))


def test_physical_finite_flips_control_all_four_residues():
    # Eight fine labels and eleven finite Paley positions permit all multiplicities.
    weights, f, t, h = (4, 1, 3), 8, 12, 12
    u0, v0, w0 = design(weights)[0]
    labels = oriented_quartets(sum(weights))[0]
    positions, signs = abs(labels) - 1, np.sign(labels)
    pivot_minor = w0[positions] * signs[:, None]
    residues = np.array(list(product(range(2), repeat=4)))
    for pivots in combinations(range(sum(weights)), 4):
        if len(np.unique(residues @ pivot_minor[:, pivots].T % 2, axis=0)) == 16:
            break
    else:
        raise AssertionError("the four odd-weight rows have no binary pivot minor")

    u, v, w, fine_sign = fine_design(weights, f)
    conf, spatial = spatial_matrices(h - 1)
    rows = group_matrix(u, v, w, t, conf, spatial)[positions*f*h] * signs[:, None]
    coarse_sign = np.resize(np.array([1, -1, -1]), sum(weights))
    word = np.broadcast_to(coarse_sign[:, None], (sum(weights), h)).copy()
    def raw_score(coarse_word):
        return rows @ (coarse_word[:, None, :] * fine_sign[None, :, None]).ravel()

    initial = raw_score(word)
    np.testing.assert_array_equal(initial % 8, np.full(4, 4))
    coarse = -(u0 + v0 + w0) + t*v0
    steps = []
    for j in pivots:
        changed = word.copy()
        changed[j, 1] *= -1
        delta = raw_score(changed) - initial
        prediction = -2 * coarse_sign[j] * signs * (f*coarse[positions, j] + t*w0[positions, j])
        np.testing.assert_array_equal(delta, prediction)
        assert (delta % 8 == 0).all()
        steps.append(delta // 8)
    choices = np.array(list(product(range(f), repeat=4)))
    assert len(np.unique(choices @ np.array(steps) % f, axis=0)) == f**4
    target = np.array([12, -4, 4, -4])
    allowed = np.all((initial + 8*choices @ np.array(steps) - target) % (8*f) == 0, axis=1)
    chosen, = choices[allowed]
    for j, number in zip(pivots, chosen):
        word[j, 1:number + 1] *= -1
    np.testing.assert_array_equal(raw_score(word) % (8*f), target % (8*f))


def oriented_bulk_at_group_orbits(u, v, w, conf, spatial, groups, layout):
    group_indices = abs(groups) - 1
    group_signs = np.sign(groups)
    ell = 3
    core = np.kron(H2, H2)[1:, 1:]
    ones = np.ones_like(core)
    bulk = (np.kron(np.kron(u, spatial), core) + np.kron(np.kron(v, spatial), ones)
            + np.kron(w, np.kron(np.eye(4, dtype=int), ones - 2*np.eye(ell, dtype=int))
                      + np.kron(conf, ones)))
    physical = group_signs[:, None, :] * (group_indices[:, None, :] * ell
                                           + np.arange(1, ell + 1)[None, :, None])
    oriented_bulk = paired_coordinates(bulk, physical)
    return oriented_bulk.reshape(len(groups), ell, 4, len(bulk))[layout], physical.ravel()


def extra_orbit(y, z, physical_labels):
    bulk_word = np.repeat(y, 3)[abs(physical_labels) - 1] * np.sign(physical_labels)
    first_extra = np.r_[bulk_word, z]
    coefficients = first_extra.reshape(-1, 4) * [1, -1, -1, -1]
    orbit = np.einsum("wq,qab->awb", coefficients, LEFT).reshape(4, len(first_extra))
    np.testing.assert_array_equal(orbit[0], first_extra)
    return orbit


def test_full_donor_and_extra_quaternion_row_at_width_99():
    u, v, w, fine_sign = fine_design((8, 1, 7), 2)
    conf, spatial = spatial_matrices(3)
    groups = oriented_quartets(128)
    group = group_matrix(u, v, w, 4, conf, spatial)
    coarse_sign = [1, 1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1, 1, 1, 1]
    word = np.repeat(np.array(coarse_sign)[:, None], 4, axis=1)
    word[0] = [1, 1, -1, -1]
    y = (word[:, None, :] * fine_sign[None, :, None]).ravel()
    group_indices = abs(groups) - 1
    group_signs = np.sign(groups)
    np.testing.assert_array_equal((group @ y)[group_indices[0]] * group_signs[0],
                                  [12, -4, -4, -4])
    y[13] *= -1
    scores = (group @ y)[group_indices] * group_signs
    np.testing.assert_array_equal(scores[0], [10, -2, -2, -2])
    ordinary = np.where(np.all(abs(scores) == 2, axis=1))[0]
    assert sorted(np.prod(np.sign(scores[ordinary]), axis=1)) == [-1, 1, 1, 1]

    donor = paley_quaternion_blocks(11).reshape(3, 4, 12)
    z = donor[0, 0].copy()
    z[1] *= -1
    rotations = [sign * unit for unit in LEFT for sign in (1, -1)]
    used = set()
    layout, tails = [], []
    for r, donor_rows in enumerate(donor):
        demand = donor_rows @ z
        match = next((label, rot) for label in ([0] if r == 0 else ordinary)
                     if label not in used for rot in rotations
                     if np.array_equal(rot @ demand, -scores[label]))
        label, rotation = match
        used.add(label)
        layout.append(label)
        tails.append(rotation @ donor_rows)

    ell = 3
    native_bulk, physical_labels = oriented_bulk_at_group_orbits(u, v, w, conf, spatial, groups, layout)
    native_bulk = native_bulk.reshape(36, 384)
    native_tail = np.repeat(np.asarray(tails)[:, None], ell, axis=1).reshape(36, 12)
    native = np.column_stack((native_bulk, native_tail))
    extra = extra_orbit(y, z, physical_labels)
    real = np.vstack((native, extra))
    np.testing.assert_array_equal(real @ real.T, 396*np.eye(40, dtype=int))
    check_quaternion_blocks_and_gram(real)

    # Each trade reverses two entire quaternion entries and fixes the donor.
    # These nine disjoint trades all preserve this specific native assignment.
    trades = [(36, 45), (37, 46), (38, 47), (60, 69), (61, 70), (62, 71),
              (84, 93), (85, 94), (86, 95)]
    assert len({slot for trade in trades for slot in trade}) == 2*len(trades)
    single_masks = np.ones((len(trades), 99), dtype=int)
    for mask, trade in zip(single_masks, trades):
        mask[list(trade)] = -1
        changed = extra * np.repeat(mask, 4)
        assert not (native @ changed.T).any()

    # Independent choices give 512 extensions. Split each quaternion row into
    # the two complex rows for the right-i action and check their cross Gram.
    choices = np.array(list(product(range(2), repeat=len(trades))))
    masks = 1 + choices @ (single_masks - 1)
    assert len(np.unique(masks, axis=0)) == 512
    selected = masks[[0, 1, 3, 64, 91, 256, 455, 511]]

    def complex_rows(real_row):
        words = selected[:, :, None] * real_row.reshape(99, 4)
        # The directed i-pairs in each quartet are (1,i) and (j,-k).
        a = words[:, :, [0, 2]].reshape(len(words), -1)
        b = (words[:, :, [1, 3]] * [-1, 1]).reshape(len(words), -1)
        return (a + b)//2, (b - a)//2

    first_real, first_imag = complex_rows(extra[0])
    second_real, second_imag = complex_rows(extra[2])
    assert np.all(abs(first_real) + abs(first_imag) == 1)
    assert np.all(abs(second_real) + abs(second_imag) == 1)
    assert not (first_real @ second_real.T + first_imag @ second_imag.T).any()
    assert not (first_imag @ second_real.T - first_real @ second_imag.T).any()


def test_marked_column_and_independent_extensions_at_two_scales():
    # Introduce an inner alternative on a two-row quaternion frame of width 5.
    paley = paley_quaternion_blocks(19).reshape(5, 4, 20)
    anchor, default = paley[:2]
    inner = np.stack((default, default.copy()))
    inner[1, :, 4:12] *= -1
    marked = slice(12, 16)
    np.testing.assert_array_equal(inner[0, :, marked], inner[1, :, marked])
    for alternative in inner:
        assert not (anchor @ alternative.T).any()
    z = anchor[0].copy()
    z[12] *= -1
    np.testing.assert_array_equal(inner[0] @ z, inner[1] @ z)
    for candidate in inner:
        # Within each row quartet, all four physical columns at the mark have one color.
        assert np.ptp(np.prod(candidate[:, marked], axis=0)) == 0

    # Introduce an outer alternative at width 101, retaining all three
    # descendants of each input row. The tail always uses the same coordinates.
    u, v, w, fine_sign = fine_design((7, 0, 9), 2)
    conf, spatial = spatial_matrices(3)
    group = group_matrix(u, v, w, 4, conf, spatial)
    groups = oriented_quartets(128)
    coarse = [-1, 1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1]
    y = np.repeat((np.array(coarse)[:, None] * fine_sign).ravel(), 4)
    def scores():
        return (group @ y)[abs(groups) - 1] * np.sign(groups)

    np.testing.assert_array_equal(scores()[0], [20, 4, 4, 4])
    y[6] *= -1
    # Orbits 14, 23 and 30 each meet the same marked-column demand
    # from the nonanchor row and are preserved by the outer trade below.
    selected = [0, 14, 23, 30]
    target = -scores()[selected]
    units = [sign * unit for unit in LEFT for sign in (1, -1)]
    donor_rows = [anchor, default, default, default]
    rotations = [next(rot for rot in units if np.array_equal(rot @ (row @ z), requested))
                 for row, requested in zip(donor_rows, target)]
    bulk, labels = oriented_bulk_at_group_orbits(u, v, w, conf, spatial, groups, selected)
    normalized = np.array([rotation.T @ cluster for rotation, cluster in zip(rotations, bulk)])

    def lift(cluster, row):
        return np.concatenate((cluster, np.repeat(row[None], 3, axis=0)), axis=2)

    fixed = lift(normalized[0], anchor).reshape(12, 404)
    placements = np.stack([[lift(cluster, variant) for variant in inner]
                           for cluster in normalized[1:]])
    for placement in placements:
        for descendants, suffix in zip(placement, inner):
            np.testing.assert_array_equal(descendants[:, :, -20:], np.repeat(suffix[None], 3, axis=0))
    older = placements.reshape(6, 3, 4, 404)
    newer = np.stack([extra_orbit(y, z, labels)]*2)
    for slot in (12, 15):
        newer[1, :, 4*slot:4*slot + 4] *= -1
    np.testing.assert_array_equal(newer[0, :, -20:], newer[1, :, -20:])
    for descendants in older[1:]:
        np.testing.assert_array_equal(older[0, :, :, 396:400], descendants[:, :, 396:400])
    # With distinct orbits the two bulks have zero cross Gram. Every pair
    # of physical indices contributes exactly the donor's scalar cross Gram.
    for left, right in combinations(placements, 2):
        for p, q in product(range(2), repeat=2):
            real_scale = 20 if p == q else 4
            expected = np.tile(real_scale * np.eye(4, dtype=int), (3, 3))
            np.testing.assert_array_equal(left[p].reshape(12, 404) @ right[q].reshape(12, 404).T,
                                          expected)

    # Between the two introductions, and between different real roles at
    # one introduction, all choices are independent. A single older choice
    # supplies all three descendants within any one real role.
    for prior, latest in product(older, newer):
        assembled = np.vstack((fixed, prior.reshape(12, 404), latest))
        np.testing.assert_array_equal(assembled @ assembled.T, 404*np.eye(28, dtype=int))
        check_quaternion_blocks_and_gram(assembled)
    for first, second in combinations(range(4), 2):
        assert not (older[:, :, first].reshape(-1, 404) @ older[:, :, second].reshape(-1, 404).T).any()
        assert not (newer[:, first] @ newer[:, second].T).any()
