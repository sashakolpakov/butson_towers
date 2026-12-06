from itertools import combinations, product

import numpy as np
import pytest
from sympy import Matrix


def test_repeated_head_depends_on_the_relative_imaginary_mask():
    root = (1, 1j, -1, -1j)
    tails = np.asarray(list(product(root, repeat=4)))
    donor = np.asarray([[root[(x * j) % 4] for j in range(4)] for x in range(4)])
    for j, count in ((1, 4), (2, 0), (3, 4)):
        native = np.column_stack((np.array([[1, 1], [1, -1]]), donor[[0, j]]))
        options = np.column_stack((np.ones((len(tails), 2)), tails))
        passing = np.all(options @ native.conj().T == 0, axis=1)
        assert np.count_nonzero(passing) == count


def test_three_disjoint_spanning_trees_cover_the_base_grid():
    trees = [set() for _ in range(3)]
    for right in range(9):
        owner, step = divmod(right, 3)
        path_pair = (step, step + 1)
        trees[owner].update((left, 4 + right) for left in path_pair)
        remaining = sorted(set(range(4)) - set(path_pair))
        for offset, left in enumerate(remaining, start=1):
            trees[(owner + offset) % 3].add((left, 4 + right))
    assert len(set.union(*trees)) == 36
    for tree in trees:
        assert len(tree) == 12
        visited = {0}
        while True:
            reached = {v for edge in tree if visited.intersection(edge) for v in edge}
            if reached <= visited:
                break
            visited.update(reached)
        assert visited == set(range(13))


def test_two_channel_repeated_head_is_found_by_pairing_eligible_halves():
    # A length-six head is duplicated at total width fourteen. Both
    # Walsh labels at inner label zero are fixed; label one is the anchor.
    root = (1, 1j, -1, -1j)
    inner = np.asarray([[root[(x * j) % 4] for j in range(4)] for x in range(4)])
    bank = np.kron(np.array([[1, 1], [1, -1]]), inner)
    native = bank[[0, 4, 1]]
    tail_words = np.asarray(list(product(root, repeat=8)))
    direct = np.all(tail_words @ native.conj().T == [0, 0, -6], axis=1)

    half_words = np.asarray(list(product(root, repeat=4)))
    eligible = half_words[np.sum(half_words, axis=1) == 0]
    missing = inner[1:]
    # Check the dual-lattice criterion in the coordinate space of the
    # missing rows. The conjugate row coefficients below represent u*.
    coefficients = (eligible.conj() @ missing.T) / 4
    dual_generators = np.column_stack((missing[:, 0],
                                      (missing[:, 1:] - missing[:, :1]) / (1 + 1j)))
    products = coefficients.conj() @ dual_generators
    assert np.array_equal(products, products.real.round() + 1j * products.imag.round())
    assert np.all(np.sum(coefficients.real**2 + coefficients.imag**2, axis=1) == 1)
    scores = eligible @ inner[1].conj()
    assembled = {tuple(np.concatenate((eligible[i], eligible[j])))
                 for i, j in np.argwhere(scores[:, None] + scores[None, :] == -6)}
    assert assembled
    assert assembled == {tuple(word) for word in tail_words[direct]}


@pytest.mark.parametrize("prime", [5, 13])
def test_paley_aligned_half_size_cuts_are_all_invertible(prime):
    # With support in S both before and after the transform, the input
    # coefficients lie in the kernel of the C[S-complement,S] cut.
    width = prime + 1
    chi = np.array([0] + [1 if pow(x, (prime - 1) // 2, prime) == 1 else -1
                          for x in range(1, prime)])
    points = np.arange(prime)
    conference = np.ones((width, width), dtype=int)
    conference[0, 0] = 0
    conference[1:, 1:] = chi[(points[:, None] - points[None, :]) % prime]
    assert np.array_equal(conference @ conference, prime * np.eye(width))
    # Each complementary pair gives transpose cuts; verify one of the pair.
    for subset in combinations(range(1, width), width // 2 - 1):
        inside = (0,) + subset
        outside = sorted(set(range(width)) - set(inside))
        cut = conference[np.ix_(outside, inside)]
        assert Matrix(cut).det(method="domain-ge") != 0
