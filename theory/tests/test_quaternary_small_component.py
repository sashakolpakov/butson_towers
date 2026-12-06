"""Local Gram recovery, exact fractional resolutions and rejected parity patterns."""

from itertools import combinations, product

import pytest
from sympy import I, Matrix, Rational, ZZ_I, eye, sqrt, zeros

from theory.code.quaternary_small_component import (
    complete_small_flat_component, exceptional_component_bound, find_exceptional_third, one_third_splits,
)
from theory.tests.test_quaternary_four_bank_transfer import SIX, TEN


UNITS = (1,I,-1,-I)


def literal(columns):
    return Matrix([[UNITS[e] for e in row] for row in zip(*columns)])


def check_result(gram, columns):
    assert columns is not None
    m = literal(columns)
    assert m*m.H == gram
    assert m.H*m == m.rows*eye(m.cols)


def test_every_triple_and_every_prescribed_pivot_on_an_order_six_donor():
    source = tuple(zip(*SIX[0]))
    for triple in combinations(source,3):
        y = literal(triple)
        gram = y*y.H
        for i, col in enumerate(triple):
            specified = tuple((e+i+1) % 4 for e in col)
            basis = complete_small_flat_component(gram, flat_column=specified)
            assert basis[0] == specified
            check_result(gram, basis)


def test_nonterminal_orthogonal_blocks_and_rank_one():
    source = tuple(zip(*TEN))
    groups = (source[:2], source[2:5], source[5:7], source[7:9], source[9:])
    all_columns = []
    for group in groups:
        y = literal(group)
        gram = y*y.H
        basis = complete_small_flat_component(gram, flat_column=group[0] if len(group)==3 else None)
        check_result(gram,basis)
        all_columns.extend(basis)
    check_result(len(source)*eye(len(source)), all_columns)


def test_three_classes_give_an_exact_positive_resolution_with_no_possible_pair():
    s = 2
    physical = [tuple(x for x in (0,a,b) for _ in range(s)) for a,b in product(range(4),repeat=2)]
    frame = literal(physical)
    gram = Rational(3,16)*frame*frame.H
    assert gram**2 == 6*gram and gram.diagonal() == Matrix([[3]*6])
    assert all((literal((a,b)).H*literal((a,b)))[0,1] != 0 for a,b in combinations(physical,2))
    assert complete_small_flat_component(gram, flat_column=physical[0]) is None


def test_three_mutually_unbiased_coordinate_bases_fail_the_two_color_test():
    h = (1+I)/sqrt(2)
    half = Matrix([[sqrt(2),0,h,h,h,h], [0,sqrt(2),h,-h,I*h,-I*h]])
    gram = (half.H*half).applyfunc(lambda z:z.expand())
    assert gram**2 == 6*gram
    assert all(x.as_real_imag()[0].is_Integer and x.as_real_imag()[1].is_Integer for x in gram)
    assert complete_small_flat_component(gram) is None


def test_real_sign_case_and_complex_coordinate_gauge():
    old = ((0,0,0,0), (0,2,0,2), (0,0,2,2))
    gauge = (1,3,2,0)
    columns = tuple(tuple((e+z) % 4 for e,z in zip(col,gauge)) for col in old)
    y = literal(columns)
    check_result(y*y.H, complete_small_flat_component(y*y.H, flat_column=columns[1]))


def test_errors_report_noneligible_column_and_invalid_dimensions():
    y = literal(tuple(zip(*SIX[0]))[:3])
    with pytest.raises(ValueError, match="eligible"):
        complete_small_flat_component(y*y.H)
    with pytest.raises(ValueError, match="range"):
        complete_small_flat_component(y*y.H, flat_column=tuple(zip(*SIX[0]))[3])
    with pytest.raises(ValueError, match="diagonal"):
        complete_small_flat_component(4*eye(4))
    with pytest.raises(ValueError, match="square"):
        complete_small_flat_component(zeros(2,3))


def test_all_four_column_relations_with_three_or_more_ratios_per_pair():
    # A common rephasing of each physical row fixes its first entry.
    # Rephasing the four columns fixes the first independent row to ones.
    units = tuple(ZZ_I(x, y) for x, y in ((1,0), (0,1), (-1,0), (0,-1)))
    patterns = [(units[0], *tail) for tail in product(units, repeat=3)]
    ones = patterns[0]
    planes = set()
    for a, b in combinations(patterns[1:], 2):
        u, v = [a[j]-1 for j in (1,2,3)], [b[j]-1 for j in (1,2,3)]
        cross = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
        normal = (-sum(cross), *cross)
        if not all(normal):
            continue
        # Normalize without division. Two possible normals represent
        # the same hyperplane exactly when their unit-pattern sets agree,
        # since each set contains the three independent rows used here.
        plane = tuple(k for k, row in enumerate(patterns)
                      if not sum(x*y for x, y in zip(normal, row)))
        planes.add(plane)

    passed = set()
    conjugate = {z: ZZ_I(z.x, -z.y) for z in units}
    for plane in planes:
        if all(len({patterns[k][i]*conjugate[patterns[k][j]] for k in plane}) >= 3
               for i, j in combinations(range(4), 2)):
            passed.add(plane)
    # The nine allowed unit-coefficient normals through the all-ones row.
    target = {
        tuple(k for k, row in enumerate(patterns) if not sum(x*y for x, y in zip(c, row)))
        for c in patterns if not sum(x*y for x, y in zip(c, ones))
    }
    assert passed == target and len(passed) == 9
    assert {len(plane) for plane in passed} == {9}


def test_exceptional_components_are_excluded_by_the_actual_prefix_rank():
    # Order eighteen as a quaternary Paley square C+iI, with p=17.
    p = 17
    residues = {x*x % p for x in range(1,p)}
    def entry(i, j):
        if i == j:
            return 1
        return 0 if p in (i,j) or (i-j) % p in residues else 2
    square = tuple(tuple(entry(i,j) for j in range(p+1)) for i in range(p+1))
    assert exceptional_component_bound(square[:1]) == 4
    assert exceptional_component_bound(square[:4]) == 0
    assert exceptional_component_bound(square) == 0
    assert exceptional_component_bound(TEN[:1]) == 0
    with pytest.raises(ValueError, match="2 modulo 4"):
        exceptional_component_bound(((0, 0, 0, 0),))


def test_third_split_finds_a_literal_local_phase_change_in_both_exceptional_class_types():
    cells = tuple(tuple(x for x in (0, a, b) for _ in range(2)) for a,b in product(range(4), repeat=2))
    mixed = tuple((0,0) + tuple((a+s*j) % 4 for j in range(4))
                  for s in (0,1) for a in range(4))
    gauge = (0, 2, 1, 1, 3, 2)
    for words in (cells, mixed):
        words = tuple(tuple((x+y) % 4 for x,y in zip(col,gauge)) for col in words)
        triple, sites = find_exceptional_third(words)
        cols = [words[j] for j in triple]
        frame = literal(cols)
        assert len(sites) == 2 and frame.rank() == 3
        if words[0] == gauge and len(words) == 8:
            assert sites == (0, 1)
        for phase in range(4):
            changed = tuple((a+phase) % 4 if i in sites else a for i,a in enumerate(cols[0]))
            assert frame.row_join(literal((changed,))).rank() == 3
    nine = [(0,x,y,z) for x,y,z in product(range(4), repeat=3)
            if 1+UNITS[x]+UNITS[y]+UNITS[z] == 0]
    simplex = tuple(zip(*(nine+nine)))
    assert find_exceptional_third(simplex) is None
    assert find_exceptional_third(tuple(zip(*SIX[0]))) is None
    assert one_third_splits((cells[0], cells[0], cells[1])) == ()
