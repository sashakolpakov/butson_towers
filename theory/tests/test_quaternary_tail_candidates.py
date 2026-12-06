from fractions import Fraction
from itertools import product

import numpy as np
import pytest
from sympy import Matrix, ZZ, zeros
from sympy.matrices.normalforms import smith_normal_form

from theory.code import quaternary_tail_candidates as module
from theory.code.finite_mod128 import paley_exponents


def test_pivot_margins_accept_a_known_frame_and_rule_out_another():
    # The eight remaining rows of the order-14 Paley matrix witness every
    # pivot. Here the exact triangle bound is an equality at every column.
    p = paley_exponents(13)
    source = np.where(p == 3, -1, p)
    indices = [0, 1, 2, 3, 7, 10]
    others = [j for j in range(14) if j not in indices]
    c, b = source[np.ix_(indices, indices)], source[np.ix_(indices, others)]
    assert module.singleton_pivot_margins(c.tolist(), b.tolist()) == (0,) * 8
    np.testing.assert_array_equal(c @ b + b @ source[np.ix_(others, others)], 0)
    with pytest.raises(ValueError):
        module.singleton_pivot_margins(np.abs(c), b)

    # The order-126 conference starting frame stays orthogonal when we
    # negate every third tail row. Coherence forces a single pivot, and
    # the score bound then rules out every pivot, even one further row.
    p = paley_exponents(61)
    c = np.where(p == 3, -1, p)
    b = np.array([[1 - 2 * ((r & j).bit_count() % 2) for j in range(64)]
                  for r in range(2, 64)], dtype=np.int8)
    assert max(module.singleton_pivot_margins(c, b)) == 0
    b[::3] *= -1
    assert module.conference_tail_coherence(b).forces_singleton
    margins = module.singleton_pivot_margins(c, b)
    assert (min(margins), max(margins)) == (-2500, -536)


def test_coherence_distinguishes_two_subsets_of_the_same_real_donor():
    # At width 498 the old all-subsets cutoff fails: 14² * 498 > 242².
    # A Walsh character's sum on the omitted rows gives an independent
    # coherence computation, indexed by the XOR of the two column labels.
    b = 256
    omitted = {1, 29, 59, 79, 86, 116, 132, 143, 151, 185, 188, 200, 218, 228}
    walsh = np.array([[1 - 2 * ((r & c).bit_count() % 2) for c in range(b)]
                      for r in range(b)], dtype=np.int8)
    for removed, expected, forced in ((omitted, 8, True), (set(range(14)), 14, False)):
        panel = walsh[[r for r in range(b) if r not in removed]]
        cert = module.conference_tail_coherence(panel)
        j, k = cert.column_pair
        assert cert.native_rows == 242 and cert.tail_width == b
        assert cert.maximum_odd_support == 27
        assert cert.coherence == expected
        assert cert.column_product == -sum(int(walsh[r, j ^ k]) for r in removed)
        assert cert.forces_singleton is forced
    assert 14**2 * 498 > 242**2


def test_nonsingleton_row_survives_the_coherence_test_at_width_six():
    panel = [[1, 1, 1, 1], [1, -1, 1, -1]]
    cert = module.conference_tail_coherence(panel)
    assert cert.coherence == 2 and cert.maximum_odd_support == 3
    assert not cert.forces_singleton
    prefix = [(1, 0, 0, 0, 0, 0), (0, 1, 0, 2, 0, 2)]
    row = (0, 0, 2, 3, 1, 1)
    assert row in module.quaternary_tail_candidates(prefix, row[:2])
    assert sum(value % 2 for value in row[2:]) == 3


@pytest.mark.parametrize("bad", [[], [[1, 1]], [[1] * 4] * 2,
                                 [[1, 1, 1, 1], [1, -1, 0, -1]],
                                 np.array([[1.0, 1.0], [1.0, -1.0]])])
def test_coherence_rejects_invalid_real_frames(bad):
    with pytest.raises(ValueError):
        module.conference_tail_coherence(bad)


def brute_force(prefix, head, width):
    units = (1, 1j, -1, -1j)
    answers = set()
    for tail in product(range(4), repeat=width - len(head)):
        row = head + tail
        if all(sum(units[a] * units[b].conjugate() for a, b in zip(row, old)) == 0
               for old in prefix):
            answers.add(row)
    return answers


def test_every_short_head_against_unrestricted_enumeration():
    # Two rows of F_4, with a different phase applied to each column.
    prefix = [(1, 0, 2, 3), (1, 1, 0, 2)]
    for prefix_length in (1, 2):
        for head_length in range(5):
            for head in product(range(4), repeat=head_length):
                rows = prefix[:prefix_length]
                expected = brute_force(rows, head, 4)
                actual = list(module.quaternary_tail_candidates(rows, head))
                assert len(actual) == len(expected) and set(actual) == expected


def test_free_coordinate_count_and_inconsistent_affine_system(monkeypatch):
    # Both coefficient rows have tail (1,1), so the tail rank is one.
    prefix = [(0, 0, 0, 0), (2, 2, 0, 0)]
    trials = []

    def counted_product(*args, **kwargs):
        for assignment in product(*args, **kwargs):
            trials.append(assignment)
            yield assignment

    monkeypatch.setattr(module, "product", counted_product)
    head = (0, 2)
    assert set(module.quaternary_tail_candidates(prefix, head)) == brute_force(prefix, head, 4)
    assert trials == [(0,), (1,), (2,), (3,)]
    trials.clear()
    assert list(module.quaternary_tail_candidates(prefix, (0, 0))) == []
    assert trials == []


def test_known_paley_six_completion_with_and_without_fixed_phase():
    paley = paley_exponents(5)
    head = tuple(map(int, paley[-1, :2]))
    missing_row = tuple(map(int, paley[-1]))
    assert list(module.quaternary_tail_candidates(paley[:-1], head)) == [missing_row]
    phased_rows = {tuple((e + phase) % 4 for e in missing_row) for phase in range(4)}
    assert set(module.quaternary_tail_candidates(paley[:-1], ())) == phased_rows


def test_odd_gaussian_batch_against_an_independent_integer_system(monkeypatch):
    # Use independent real and imaginary tail variables, imposing x+y-2z=1
    # at every cell. Compare column lattices before and after adding the RHS.
    def smith_factors(matrix):
        diagonal = smith_normal_form(matrix, domain=ZZ).diagonal()
        return tuple(abs(value) for value in diagonal if value)

    prefix = [(0, 1, 2, 3), (2, 3, 2, 3)]
    units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    calls = []
    hnf = module.hermite_normal_form

    def counted_hnf(matrix):
        calls.append(matrix.shape)
        return hnf(matrix)

    monkeypatch.setattr(module, "hermite_normal_form", counted_hnf)
    for split in (1, 2, 3):
        b = 4 - split
        coefficients = []
        for row in prefix:
            conjugate = [units[-exponent % 4] for exponent in row[split:]]
            re, im = map(list, zip(*conjugate))
            coefficients.extend([re + [-x for x in im] + [0] * b,
                                 im + re + [0] * b])
        for j in range(b):
            axis = [int(i == j) for i in range(b)]
            coefficients.append(axis + axis + [-2 * x for x in axis])
        system = Matrix(coefficients)
        before = smith_factors(system)
        heads = list(product(range(4), repeat=split))
        expected = []
        for head in heads:
            rhs = []
            for row in prefix:
                terms = [units[(x - y) % 4] for x, y in zip(head, row)]
                rhs.extend(-sum(parts) for parts in zip(*terms))
            expected.append(smith_factors(system.row_join(Matrix(rhs + [1] * b))) == before)
        assert module.odd_gaussian_tail_membership(prefix, iter(heads)) == tuple(expected)
    assert len(calls) == 3


def test_odd_gaussian_membership_scope_and_known_completion():
    # At a one-coordinate tail an odd value of norm nine is still accepted.
    assert module.odd_gaussian_tail_membership([(0,) * 4], [(0,) * 3]) == (True,)
    assert list(module.quaternary_tail_candidates([(0,) * 4], (0,) * 3)) == []
    assert module.odd_gaussian_tail_membership([(0,) * 3], [(0, 0)]) == (False,)
    paley = paley_exponents(5)
    for split in range(7):
        assert module.odd_gaussian_tail_membership(
            paley[:3], paley[3:, :split]
        ) == (True, True, True)
    assert module.odd_gaussian_tail_membership(zeros(0, 2), [(), ()]) == (True, True)
    assert module.odd_gaussian_tail_membership([(0, 0)], [(1, 3), (1, 1)]) == (True, False)
    assert module.odd_gaussian_tail_membership([(0, 0)], []) == ()


@pytest.mark.parametrize("prefix,heads,width", [
    ([], [()], None), ([(0, 0)], [(0,), ()], None), ([(0, 0)], [(1, 2, 3)], None),
    ([(0, 0)], [(4,)], None), ([(0, 1), (2, 3)], [], None), ([], zeros(0, 4), 2),
    ([(0, 0)], [1], None), ([(0, 0)], 3, None),
])
def test_invalid_odd_gaussian_membership_inputs(prefix, heads, width):
    with pytest.raises(ValueError):
        module.odd_gaussian_tail_membership(prefix, heads, width=width)


def test_zero_equations_and_zero_unknowns():
    expected = {(2,) + tail for tail in product(range(4), repeat=2)}
    assert set(module.quaternary_tail_candidates([], (2,), width=3)) == expected
    assert set(module.quaternary_tail_candidates(zeros(0, 3), (2,))) == expected
    assert list(module.quaternary_tail_candidates([], (), width=0)) == [()]
    assert list(module.quaternary_tail_candidates([(0, 0)], (1, 3))) == [(1, 3)]
    assert list(module.quaternary_tail_candidates([(0, 0)], (1, 1))) == []


@pytest.mark.parametrize("prefix,head,width", [
    ([], (), None), ([], (), -1), ([], (), 2.5), (zeros(0, 5), (), 4),
    ([(0, 0)], (1, 2, 3), None), ([(0, 2)], (1.0,), None),
    ([(0, 4)], (), None), ([(0, 0), (1,)], (), None), ([0, 1], (), None),
    ([(0, 1), (2, 3)], (), None), ([(0, 1)], (), 3),
])
def test_invalid_inputs(prefix, head, width):
    with pytest.raises(ValueError):
        list(module.quaternary_tail_candidates(prefix, head, width=width))


def test_uniform_pair_conflicts_count_occurrences_exactly():
    pools = [[(0, 0)], [(0, 0), (1, 3), (3, 1)], [(2, 0)]]
    third = Fraction(1, 3)
    assert module.uniform_conflict_probabilities(pools) == (
        (0, third, 0), (third, 0, 2 * third), (0, 2 * third, 0),
    )
    assert module.uniform_conflict_probabilities([]) == ()
    for invalid in ([[]], [[(0,)], [(0, 1)]], [[(4,)]]):
        with pytest.raises(ValueError):
            module.uniform_conflict_probabilities(invalid)


def test_binary_choices_recover_a_full_known_section():
    # The selected principal six rows and columns cut out C_6+iI in C_14+iI.
    small = (0, 1, 2, 3, 7, 10)
    others = tuple(i for i in range(14) if i not in small)
    order = small + others
    paley = (1 - paley_exponents(13)) % 4
    rows = [tuple(int(paley[i, j]) for j in order) for i in order]
    prefix = rows[:6]
    pools = [tuple(module.quaternary_tail_candidates(prefix, row[:6])) for row in rows[6:]]
    assert [len(pool) for pool in pools] == [2] * 8
    probs = module.uniform_conflict_probabilities(pools)
    assert all(probs[i][j] == Fraction(1, 2) for i in range(8) for j in range(i))

    def orthogonal(section):
        return all(not module._inner(a, b) for i, a in enumerate(section) for b in section[:i])

    good = [section for section in product(*pools) if orthogonal(section)]
    assert len(good) == 2
    chosen = module.select_binary_section(pools)
    assert chosen in good and orthogonal(tuple(prefix) + chosen)
    for fixed in pools[0]:
        assert module.select_binary_section([(fixed,), *pools[1:]]) in good


def test_binary_selection_handles_impossible_and_empty_lists():
    assert module.select_binary_section([]) == ()
    assert module.select_binary_section([[]]) is None
    assert module.select_binary_section([[(0, 0)], [(0, 0), (1, 1)]]) is None
    with pytest.raises(ValueError):
        module.select_binary_section([[(0,), (1,), (2,)]])
    with pytest.raises(ValueError):
        module.select_binary_section([[(0,)], [(0, 1)]])
