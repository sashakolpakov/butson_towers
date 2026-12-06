"""Unrestricted bulk signs, their exact mod-eight counts, and joint donor scores."""

from collections import Counter
from itertools import product

import numpy as np
import pytest

from theory.code.odd_scores_mod_eight import sign_scores_mod_eight
from theory.tests.test_quaternion_scalar_group_extra_row import (
    LEFT, design, fine_design, group_matrix, oriented_quartets,
    paley_quaternion_blocks, spatial_matrices,
)


def test_counts_agree_with_sign_enumeration():
    random = np.random.default_rng(18121)
    for width in range(1, 9):
        words = np.array(list(product((-1, 1), repeat=width)))
        for height in (1, 2, 4, 7):
            matrix = 2 * random.integers(-6, 7, size=(height, width)) + 1
            histogram = Counter(map(tuple, words @ matrix.T % 8))
            requests = set(histogram)
            requests.update(tuple(x) for x in random.integers(8, size=(15, height)))
            for target in requests:
                result = sign_scores_mod_eight(matrix, target)
                assert result.count == histogram[target]
                if result.signs is not None:
                    np.testing.assert_array_equal(matrix @ result.signs % 8, target)
                else:
                    assert not result.count


@pytest.mark.parametrize(("matrix", "targets"), [
    ([], []), ([[]], [0]), ([[3, 2]], [0]), ([[1], [3, 1]], [0, 0]),
    ([[3]], []), ([[3]], [0, 1]), ([[1.5]], [0]),
])
def test_malformed_score_system(matrix, targets):
    with pytest.raises((ValueError, TypeError)):
        sign_scores_mod_eight(matrix, targets)


def _group_orbit(first, labels):
    """Four real rows in the original (uncompressed) group coordinate order."""
    labels = labels.ravel()
    oriented = first[abs(labels) - 1] * np.sign(labels)
    coefficients = oriented.reshape(-1, 4) * [1, -1, -1, -1]
    expanded = np.einsum("wq,qab->awb", coefficients, LEFT).reshape(4, len(first))
    physical = np.empty_like(expanded)
    physical[:, abs(labels) - 1] = expanded * np.sign(labels)
    return physical


def test_three_joint_diagonal_tails_at_396_modulo_eight():
    u, v, w, _ = fine_design((8, 1, 7), 2)
    conf, spatial = spatial_matrices(3)
    group = group_matrix(u, v, w, 4, conf, spatial)
    labels = oriented_quartets(128)
    selected = labels[:3].ravel()
    fixed = group[abs(selected) - 1] * np.sign(selected)[:, None]
    donor = paley_quaternion_blocks(11)
    targets = 2 * donor - 12 * np.eye(12, dtype=int)
    tails = donor - 2 * np.eye(12, dtype=int)
    orbits = []
    for j, exponent in zip((0, 4, 8), (115, 111, 107)):
        constraints = np.vstack([fixed, *orbits])
        rhs = np.r_[targets[:, j], np.zeros(4 * len(orbits), dtype=int)]
        solution = sign_scores_mod_eight(constraints, rhs)
        assert solution.count == 1 << exponent
        orbit = _group_orbit(np.array(solution.signs), labels)
        np.testing.assert_array_equal((fixed @ orbit.T + donor @ tails[j:j+4].T) % 8, 0)
        orbits.append(orbit)
    group_words = np.vstack(orbits)
    full_gram = 3 * group_words @ group_words.T + tails @ tails.T
    np.testing.assert_array_equal((full_gram - 396 * np.eye(12, dtype=int)) % 8, 0)
    assert (full_gram != 396 * np.eye(12, dtype=int)).any()


def test_rectangle_constraints_reject_the_full_paley_bank_at_996():
    g, h = 32, 8
    u, v, w = design((31, 0, 1))[0]
    conf, spatial = spatial_matrices(h - 1)
    group = group_matrix(u, v, w, 4, conf, spatial)
    donor = paley_quaternion_blocks(227)
    m = len(donor)
    targets = 2 * donor - m * np.eye(m, dtype=int)
    labels = oriented_quartets(g * h)[:m // 4].ravel()
    assigned = {abs(label) - 1: (i, np.sign(label)) for i, label in enumerate(labels)}
    retained_residues = []
    for i in range(0, g, 2):
        for x in range(1, h // 2):
            ix, opposite = i*h + x+1, i*h + h-x
            rectangle = [ix, opposite, ix+h, opposite+h]
            row = group[ix] - group[opposite] - group[ix+h] + group[opposite+h]
            assert not (row % 4).any() and row.sum() == 0
            if all(j in assigned for j in rectangle):
                target_rows = [targets[assigned[j][0]] * assigned[j][1] for j in rectangle]
                residue = target_rows[0] - target_rows[1] - target_rows[2] + target_rows[3]
                retained_residues.append(residue % 8)
    assert len(retained_residues) == 36
    assert not np.any(np.all(np.array(retained_residues) == 0, axis=0))


def test_uniform_sampler_assigns_each_solution_one_rank():
    class Rank:
        def __init__(self, rank):
            self.rank = rank

        def randrange(self, upper):
            assert 0 <= self.rank < upper
            return self.rank

    for matrix in (np.array([[1, 3, -1, 1, 3, 5, 3, 1]]),
                   np.array([[1, 1, 3, 5, 1, 1], [3, 3, -1, 1, -3, 1]])):
        words = list(product((-1, 1), repeat=matrix.shape[1]))
        target = matrix @ words[2] % 8
        expected = {w for w in words if np.array_equal(matrix @ w % 8, target)}
        actual = {sign_scores_mod_eight(matrix, target, rng=Rank(i)).signs
                  for i in range(len(expected))}
        assert actual == expected


def test_rectangle_tail_space_exact_by_enumeration():
    from theory.code.odd_scores_mod_eight import rectangle_tail_space

    random = np.random.default_rng(1348)
    width = 8
    for _ in range(20):
        donor = random.choice((-1, 1), size=(12, width))
        assignment = np.arange(1, 13).reshape(3, 4) * random.choice((-1, 1), size=(3, 4))
        space = rectangle_tail_space(donor, assignment)
        masks = set()
        if space is not None:
            masks.add(space.particular)
            for v in space.basis:
                masks |= {x ^ v for x in masks}
        expected = set()
        for word in product((-1, 1), repeat=width):
            scores = (donor @ word)[abs(assignment)-1] * np.sign(assignment)
            differences = (scores[:, 2] - scores[:, 3]) % 8
            if np.all(differences == differences[0]):
                expected.add(sum(1 << j for j, y in enumerate(word) if y < 0))
        assert masks == expected


def test_restricted_counts_and_joint_sampling_at_996():
    from random import Random
    from theory.code.odd_scores_mod_eight import rectangle_tail_space

    g, h = 32, 8
    conf, spatial = spatial_matrices(h - 1)
    u, v, w = design((31, 0, 1))[0]
    group = group_matrix(u, v, w, 4, conf, spatial)
    donor = paley_quaternion_blocks(227)
    m = len(donor)
    labels = oriented_quartets(g*h)[:m//4].ravel()
    bulk = group[abs(labels)-1] * np.sign(labels)[:, None]
    assignment = np.zeros(g*h, dtype=int)
    assignment[abs(labels)-1] = np.sign(labels) * np.arange(1, m+1)
    space = rectangle_tail_space(donor, assignment.reshape(g, h))
    assert len(space.basis) == 147
    joint = np.column_stack((bulk, donor))
    solution = sign_scores_mod_eight(joint, np.zeros(m, dtype=int), rng=Random(527))
    assert solution.affine_dimension == 256
    assert solution.count == 1 << 255
    np.testing.assert_array_equal(joint @ solution.signs % 8, 0)
    fixed = sign_scores_mod_eight(bulk, -(donor @ solution.signs[g*h:]))
    assert fixed.affine_dimension == 137
    assert fixed.polar_rank == 18
    assert solution.affine_dimension - fixed.affine_dimension == 119


def test_all_56_equivariant_placements_at_116():
    from itertools import combinations
    from random import Random
    from theory.code.odd_scores_mod_eight import project_group_tails

    conf, spatial = spatial_matrices(3)
    bulk = group_matrix(*design((7, 0, 1))[0], 4, conf, spatial)
    donor = paley_quaternion_blocks(19)
    orbits = oriented_quartets(32)
    random = Random(501)
    ranks = {}
    for chosen in combinations(range(len(orbits)), 5):
        labels = orbits[list(chosen)].ravel()
        assigned = bulk[abs(labels)-1] * np.sign(labels)[:, None]
        projection = project_group_tails(assigned, donor)
        ranks[chosen] = None
        if projection is None:
            joint = np.column_stack((assigned, donor))
            assert sign_scores_mod_eight(joint, [0]*20).count == 0
            continue
        ranks[chosen] = len(projection.tails.basis)
        assert projection.bulks_per_tail * projection.tails.count == 1 << 31
        bulk_word, tail = projection.sample(random)
        np.testing.assert_array_equal((assigned @ bulk_word + donor @ tail) % 8, 0)
        fixed = sign_scores_mod_eight(assigned, -(donor @ tail))
        assert fixed.count == projection.bulks_per_tail
    assert Counter(ranks.values()) == {None: 3, 11: 1, 12: 16, 13: 4, 15: 24, 16: 8}
    for shared in combinations(range(2, 8), 4):
        assert ranks[(0, *shared)] is not None or ranks[(1, *shared)] is not None


def test_maximal_physical_quaternion_frame_at_116():
    from random import Random
    from theory.code.odd_scores_mod_eight import project_group_tails
    from theory.tests.test_quaternion_scalar_group_extra_row import (
        check_quaternion_blocks_and_gram, oriented_bulk_at_group_orbits,
    )

    g, h, ell = 8, 4, 3
    u, v, w = design((7, 0, 1))[0]
    conf, spatial = spatial_matrices(3)
    donor = paley_quaternion_blocks(19)
    orbits = oriented_quartets(g*h)
    group = group_matrix(u, v, w, 4, conf, spatial)
    for chosen, constant in [([0, 2, 3, 4, 5], True), ([0, 1, 2, 3, 4], False)]:
        x, physical_labels = oriented_bulk_at_group_orbits(u, v, w, conf, spatial, orbits, chosen)
        x = x.reshape(60, 96)
        attached = np.repeat(donor.reshape(5, 1, 4, 20), ell, axis=1).reshape(60, 20)
        prefix = np.column_stack((x, attached))
        check_quaternion_blocks_and_gram(prefix)
        np.testing.assert_array_equal(prefix @ prefix.T, 116*np.eye(60, dtype=int))
        column_product = prefix.prod(axis=0)
        assert bool(np.all(column_product == column_product[0])) == constant
        solution = sign_scores_mod_eight(prefix, [0]*60, rng=Random(191))
        if constant:
            assert solution.count == 0
            continue
        assert solution.count == 1 << 55
        physical_word = np.array(solution.signs)
        np.testing.assert_array_equal(prefix @ physical_word % 8, 0)
        original = np.empty(96, dtype=int)
        original[abs(physical_labels)-1] = physical_word[:96] * np.sign(physical_labels)
        assert np.any(np.ptp(original.reshape(32, ell), axis=1))
        tail = physical_word[-20:]
        selected = orbits[chosen].ravel()
        assigned = group[abs(selected)-1] * np.sign(selected)[:, None]
        projection = project_group_tails(assigned, donor)
        fixed_group = sign_scores_mod_eight(assigned, -(donor @ tail))
        assert fixed_group.count == projection.bulks_per_tail
        fixed_physical = sign_scores_mod_eight(x, -(attached @ tail))
        assert fixed_physical.count * projection.tails.count == 1 << 55


def test_deleting_paired_rectangles_and_rotating_one_donor_pair():
    from theory.tests.test_quaternary_scalar_group_frames import (
        K, pairs, paley_quaternary_donor, realify, scalar_bulk,
    )

    weights = (7, 0, 1)
    bulk, pairing, ell, m = scalar_bulk(weights)
    _, coarse = design(weights)
    deleted = {4*i+x for a, b, _ in list(pairs(coarse))[:3]
               for i in (a, b) for x in (2, 3)}
    assert len(deleted) == 12
    all_pairs = list(pairs(pairing))
    kept = [(i, j, sign) for i, j, sign in all_pairs if i not in deleted]
    assert all(j not in deleted for i, j, sign in kept)
    donor = realify(paley_quaternary_donor(m - 1)).reshape(m//2, 2, m)
    axes = [(ell*i+x, ell*j+x, sign) for i, j, sign in all_pairs for x in range(ell)]
    axes += [(96+j, 97+j, 1) for j in range(0, m, 2)]
    first, second, signs = np.array(axes).T
    counts = []
    for rotation in (np.eye(2, dtype=int), K):
        tail = donor.copy()
        tail[0] = rotation @ tail[0]
        rows = []
        for r, (i, j, sign) in enumerate(kept):
            for x in range(ell):
                rows.extend([np.r_[bulk[ell*i+x], tail[r, 0]],
                             np.r_[sign*bulk[ell*j+x], tail[r, 1]]])
        frame = np.array(rows)
        np.testing.assert_array_equal(frame @ frame.T, 116*np.eye(60, dtype=int))
        np.testing.assert_array_equal(frame[::2, second] * signs, -frame[1::2, first])
        np.testing.assert_array_equal(frame[1::2, second] * signs, frame[::2, first])
        constant = np.ptp(frame.prod(axis=0)) == 0
        result = sign_scores_mod_eight(frame, [0]*60)
        assert result.count == (0 if constant else 1 << 55)
        counts.append(result.count)
    assert sorted(counts) == [0, 1 << 55]


def test_maximal_quaternion_juxtaposition_at_28():
    from theory.tests.test_quaternary_scalar_group_frames import H2, check_quaternion_blocks_and_gram

    left = paley_quaternion_blocks(11)
    h = np.kron(H2, H2)[:3]
    assert np.ptp(np.prod(left, axis=0)) == 0
    for last in (-1, 1):
        symbols = np.ones((3, 4), dtype=int)
        symbols[-1, -1] = last
        right = np.einsum("rc,rq,qab->racb", h, symbols, LEFT).reshape(12, 16)
        frame = np.column_stack((left, right))
        check_quaternion_blocks_and_gram(frame)
        np.testing.assert_array_equal(frame @ frame.T, 28*np.eye(12, dtype=int))
        assert (np.ptp(frame.prod(axis=0)) == 0) == (last == left[:, 0].prod())
        expected_count = 0 if last == left[:, 0].prod() else 1 << 15
        assert sign_scores_mod_eight(frame, [0]*12).count == expected_count


def test_quaternion_maximal_assignment_by_coarse_shadow_at_116():
    from theory.tests.test_quaternary_scalar_group_frames import check_quaternion_blocks_and_gram
    from theory.tests.test_quaternion_scalar_group_extra_row import oriented_bulk_at_group_orbits

    u, v, w = design((7, 0, 1))[0]
    coarse = abs(oriented_quartets(8)) - 1
    shadows = ((1 - (u + v + w)[coarse])//2).sum(axis=1) % 2
    basis = w[coarse].sum(axis=1) % 2
    epsilon, = [bits for bits in product((0, 1), repeat=2)
                if np.array_equal(np.array(bits) @ basis % 2, shadows[0])]
    assert epsilon == (0, 1)
    # At orbit 0 remove infinity only; at orbit 1 remove infinity and zero.
    deleted = {0, 4, 5}
    retained = sorted(set(range(8)) - deleted)
    conf, spatial = spatial_matrices(3)
    bulk, _ = oriented_bulk_at_group_orbits(u, v, w, conf, spatial, oriented_quartets(32), retained)
    physical_bulk = bulk.reshape(60, 96)
    np.testing.assert_array_equal(physical_bulk.prod(axis=0), -np.ones(96, dtype=int))

    original = paley_quaternion_blocks(19)
    doubled = original.reshape(5, 4, 5, 4).transpose(0, 2, 1, 3)[:, :, :, 0]
    rotated = doubled[:, :, [0, 2, 1, 3]] * [1, -1, 1, 1]
    transformed = np.einsum("rcq,qab->racb", rotated, LEFT).reshape(20, 20)
    for donor, column_product in ((original, 1), (transformed, -1)):
        tail = np.repeat(donor.reshape(5, 4, 20), 3, axis=0).reshape(60, 20)
        np.testing.assert_array_equal(tail.prod(axis=0), np.full(20, column_product))
        frame = np.column_stack((physical_bulk, tail))
        np.testing.assert_array_equal(frame @ frame.T, 116*np.eye(60, dtype=int))
        check_quaternion_blocks_and_gram(frame)
        expected_count = 0 if column_product == -1 else 1 << 55
        assert sign_scores_mod_eight(frame, [0]*60).count == expected_count
