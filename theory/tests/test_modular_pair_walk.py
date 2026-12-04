from itertools import combinations
from random import Random

import pytest

from theory.code.modular_pair_walk import (
    apply_move, clone_energy_cascade, disjoint_moves, paired_core,
    programmed_layer, terminal_pair_move, toggle_regular_rows, twin_energy_step,
)


def check_core(rows, m):
    v = 4*m-1
    assert len(rows) == v
    assert all(0 <= row < 1 << v and row.bit_count() == 2*m-1 for row in rows)
    assert all(sum((r >> j) & 1 for r in rows) == 2*m-1 for j in range(v))
    assert all((a & b).bit_count() % 2 == 0 for a, b in combinations(rows, 2))


def direction_image(rows, u, v):
    a, b = rows[3+2*u:5+2*u]
    c, d = rows[3+2*v:5+2*v]
    return [((a >> j) & 1) + ((b >> j) & 1) -
            ((c >> j) & 1) - ((d >> j) & 1) for j in range(len(rows))]


def direction_norm_squared(rows, u, v):
    return sum(y*y for y in direction_image(rows, u, v))


def energy(rows, m):
    return 2*sum(((a & b).bit_count()-(m-1))**2 for a, b in combinations(rows, 2))


@pytest.mark.parametrize("m", [3, 5, 7, 9, 15, 17, 25])
@pytest.mark.parametrize("parity", [0, 1])
def test_exact_starter_and_disjoint_directions(m, parity):
    starter = paired_core(m, Random(3), parity)
    original = starter.rows.copy()
    check_core(original, m)
    for row in starter.orientations:
        assert sum(row) % 2 == parity
    count = len(starter.types)
    moves = list(disjoint_moves(starter))
    assert len(moves) == count//8
    if m >= 5:
        u, v = 0, 4
        row = original[3+2*u]
        dots = [4*((row & original[3+2*v+b]).bit_count()-(m-1)) for b in (0, 1)]
        assert sum(dots) == 8
    expected = []
    for k, move in enumerate(moves):
        assert direction_norm_squared(starter.rows, move.first, move.second) == 4
        active = apply_move(starter.rows, move)
        assert active.bit_count() >= count-4*k-4
        expected.append(4*active.bit_count()-4)
    check_core(starter.rows, m)
    for move, squared_norm in zip(moves, expected):
        assert direction_norm_squared(starter.rows, move.first, move.second) == squared_norm
    for move in moves:
        apply_move(starter.rows, move)
    assert starter.rows == original


def test_improved_direction_can_raise_or_lower_total_energy():
    for seed, expected in [(0, 32), (2, -160)]:
        starter = paired_core(5, Random(seed), 0)
        original_energy = energy(starter.rows, 5)
        apply_move(starter.rows, next(disjoint_moves(starter)))
        assert energy(starter.rows, 5)-original_energy == expected


@pytest.mark.parametrize("multiplicity", [2, 3, 4, 5, 6, 7, 8, 9, 11, 14, 15, 16, 17, 25, 30, 33])
@pytest.mark.parametrize("randomize", [False, True])
def test_full_gram_eigenvectors_after_programmed_switches(multiplicity, randomize):
    m = 2*multiplicity+1
    starter, moves = programmed_layer(m, Random(37) if randomize else None)
    check_core(starter.rows, m)
    for move in moves:
        assert direction_norm_squared(starter.rows, move.first, move.second) == 4
        apply_move(starter.rows, move)
    check_core(starter.rows, m)
    images = [direction_image(starter.rows, move.first, move.second) for move in moves]
    for left, right in combinations(images, 2):
        assert sum(a*b for a, b in zip(left, right)) == 0
    squares = [sum(a*a for a in vector) for vector in images]
    for move, image, eigenvalue in zip(moves, images, squares):
        assert sum(image) == 0  # the all-one bordering row
        u_rows = (3+2*move.first, 4+2*move.first)
        v_rows = (3+2*move.second, 4+2*move.second)
        for i, mask in enumerate(starter.rows):
            product = sum((2*((mask >> j) & 1)-1)*y for j, y in enumerate(image))
            assert 2*product == eigenvalue*(int(i in u_rows)-int(i in v_rows))
    if multiplicity % 2 == 0:
        assert squares == [4*m]*len(moves)
    else:
        assert squares == [4*m-8, 4*m+8]*(len(moves)//2)


@pytest.mark.parametrize("multiplicity", [2, 3, 6, 9, 16, 25, 32])
def test_twin_energy_transvection(multiplicity):
    m = 2*multiplicity+1
    starter, move, twins = twin_energy_step(m, Random(3))
    before = energy(starter.rows, m)
    check_core(starter.rows, m)
    active = apply_move(starter.rows, move)
    assert active.bit_count() == 2*len(twins)+2
    for p, q in twins:
        assert (active >> (3+2*p)) & 3 == 0
        assert (active >> (3+2*q)) & 3 == 3
    check_core(starter.rows, m)
    if multiplicity == 32:
        assert (before, energy(starter.rows, m)) == (6945408, 3010080)


@pytest.mark.parametrize("multiplicity,stages", [(7, 2), (8, 2), (16, 3), (32, 3), (33, 4)])
def test_successive_energy_moves_on_one_start(multiplicity, stages):
    m = 2*multiplicity+1
    starter, moves, groups = clone_energy_cascade(m, stages, Random(3))
    assert len(moves) == stages
    energies = [energy(starter.rows, m)]
    for j, move in enumerate(moves):
        assert direction_norm_squared(starter.rows, move.first, move.second) == 4
        active = apply_move(starter.rows, move)
        check_core(starter.rows, m)
        assert active.bit_count() == len(groups)*(1 << stages)+2
        for group in groups:
            for i, label in enumerate(group):
                assert ((active >> (3+2*label)) & 3) == 3*((i >> j) & 1)
        energies.append(energy(starter.rows, m))
    expected = 4*len(groups)*(1 << stages)+4
    for move in moves:
        assert direction_norm_squared(starter.rows, move.first, move.second) == expected
    if (multiplicity, stages) == (32, 3):
        assert energies == [31953920, 17419776, 9931776, 5989632]


@pytest.mark.parametrize("multiplicity", [2, 3, 4, 5, 6, 7, 8, 9, 12, 17])
def test_terminal_transvection_and_every_foreign_block(multiplicity):
    m = 2*multiplicity+1
    starter, selected = terminal_pair_move(m)
    check_core(starter.rows, m)
    assert all(sum(row) % 2 == 0 for row in starter.orientations)
    active = toggle_regular_rows(starter.rows, selected)
    count = len(starter.types)
    assert active == 3+sum(1 << (3+2*i) for i in range(count))
    check_core(starter.rows, m)
    for i in range(count):
        first, second = starter.rows[3+2*i:5+2*i]
        for j in range(count):
            if i != j:
                assert (((first ^ second) >> (3+2*j)) & 3).bit_count() == 1


@pytest.mark.parametrize("multiplicity", [2, 3, 4, 5, 6, 9, 17])
def test_terminal_cross_gram_and_short_vector(multiplicity):
    m = 2*multiplicity+1
    n = 4*m
    starter, selected = terminal_pair_move(m)
    toggle_regular_rows(starter.rows, selected)
    types = starter.types
    count = len(types)
    sign_rows = [[1]*n] + [[1]+[2*((mask >> j) & 1)-1 for j in range(n-1)]
                            for mask in starter.rows]
    def dot(i, j):
        return sum(a*b for a, b in zip(sign_rows[i], sign_rows[j]))
    selected_bits = [(c & 3).bit_count() % 2 for c in types]
    c = [[(-1)**(a ^ bit) for bit in row]
         for a, row in zip(selected_bits, starter.orientations)]
    cross_energy = 0
    for i, (kind, bit) in enumerate(zip(types, selected_bits)):
        p = 4+2*i+bit
        q = 4+2*i+(1-bit)
        for j, other in enumerate(types):
            qj = 4+2*j+(1-selected_bits[j])
            expected = (4*int(kind ^ 3 == other) +
                        2*((1 if kind == 0 else -1)*c[j][i] -
                           (1 if other == 0 else -1)*c[i][j]))
            assert dot(p, qj) == expected
            cross_energy += 2*expected**2
        for k in range(4):
            weighted = sum((1 if k == 0 else 2*((t >> (k-1)) & 1)-1)*z
                           for t, z in zip(types, c[i]))
            assert dot(k, p) == (0 if k in (1, 2) else -2*weighted)
            assert dot(k, q) == (2*weighted if k in (1, 2) else 0)
    assert cross_energy == 256*multiplicity**2
    z = [0]*4 + [1, -1]*count
    assert sum(sum(a*b for a, b in zip(row, z))**2 for row in sign_rows) == 8*count
