"""Compare relative column phasing with literal fourth-root joins."""

from itertools import product

import pytest
from sympy import I, Matrix, eye

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_panel_column_phases import (
    _phase_choices, join_with_bank_column_phases, transfer_with_bank_column_phases,
)
from theory.code.quaternary_panel_gluing import complete_quaternary_panel_group
from theory.tests.test_quaternary_four_bank_transfer import (
    EIGHT, FOUR, FOURTEEN, GROUPS10, GROUPS14, SIX, TEN, USED4, USED6, USED8, _check_result,
)


UNITS = (1,I,-1,-I)


def literal(rows):
    return Matrix([[UNITS[int(e)] for e in row] for row in rows])


def check_square(result):
    h = literal(result.square)
    assert (h*h.H).applyfunc(lambda x:x.expand()) == h.rows*eye(h.rows)


@pytest.mark.parametrize("square,t,groups,keep", [(TEN,4,GROUPS10,(1,3)),
                                                (FOURTEEN,6,GROUPS14,(0,3))])
def test_rephase_a_prototype_that_no_retained_row_phases_can_join(square,t,groups,keep):
    first,second = [groups[g] for g in keep]
    left = [r[:t] for r in square]
    shifts = tuple(j*j+j//2+1 for j in range(len(square)-t))
    u = [tuple((x+q)%4 for x,q in zip(square[i][t:],shifts)) for i in first]
    v = [square[i][t:] for i in second]
    proposed = [None]*len(square)
    for i,r in zip(first+second,u+v):
        proposed[i] = r
    assert complete_quaternary_panel_group(left,proposed) is None
    result = join_with_bank_column_phases(left,first,u,second,v)
    assert result.coherent_assignments == result.flat_assignments == 1
    assert result.column_phases == tuple((-q)%4 for q in shifts)
    assert result.nonflat_columns == () and result.square == square
    check_square(result)


def test_exact_counts_and_defects_against_all_width_four_phase_vectors():
    h = paley_quaternary_donor(5).tolist()
    for left,first,u,second,v in (
        ([r[:2] for r in h],(2,3),[h[2][2:],h[3][2:]],(4,5),[h[4][2:],h[5][2:]]),
        ([(0,0),(0,2),(0,3),(0,1),(0,2),(0,0)],(2,3),[(3,3,3,3),(1,3,2,0)],
         (4,5),[(3,1,1,0),(2,2,0,1)]),
    ):
        retained = first+second
        omitted = sorted(set(range(6))-set(retained))
        a,b,f = literal([left[i] for i in first]),literal([left[i] for i in second]),literal([left[i] for i in omitted]).H
        u0,v0 = literal(u),literal(v)
        flat_counts = []
        for trial in product(range(4),repeat=4):
            bank = u0*Matrix.diag(*(UNITS[x] for x in trial))
            if any(z.expand() for z in a*b.H+bank*v0.H):
                continue
            forced = (-f.inv()*(a.H*bank+b.H*v0)).applyfunc(lambda z:z.expand())
            flat_counts.append(sum(any(z not in UNITS for z in forced[:,j]) for j in range(4)))
        result = join_with_bank_column_phases(left,first,u,second,v)
        assert result.coherent_assignments == len(flat_counts)
        assert result.flat_assignments == flat_counts.count(0)
        assert len(result.nonflat_columns) == min(flat_counts)
        if not result.flat_assignments:
            assert result.square is None and result.nonflat_columns == (0,1)
            repaired = join_with_bank_column_phases(left,first,u,second,v,repair_columns=True)
            check_square(repaired)
            assert [row[:2] for row in repaired.square] == left
            for i,bank in list(zip(first,u))+list(zip(second,v)):
                for j in (2,3):
                    shift = repaired.column_phases[j] if i in first else 0
                    assert repaired.square[i][2+j] == (bank[j]+shift)%4
        else:
            assert result.flat_assignments == 2
            check_square(result)


def test_free_blocks_and_inconsistent_target_in_the_normal_equations():
    # Complementary Walsh labels on two independent pairs of physical
    # columns. Every homogeneous component has one free fourth root.
    h = literal(((0,0),(0,2)))
    u,v = h.row_join(h),h.row_join(-h)
    choices = _phase_choices(u,v,Matrix.zeros(2))
    assert sorted(len(options) for _,options in choices) == [4,4]
    for one,two in product(choices[0][1],choices[1][1]):
        d = [0]*4
        for (cols,_),values in zip(choices,(one,two)):
            for j,e in zip(cols,values):
                d[j] = e
        assert not any((z.expand()) for z in u*Matrix.diag(*(UNITS[e] for e in d))*v.H)
    assert _phase_choices(u,v,Matrix([[0,1],[0,0]])) is None


def test_refuses_noncomplementary_or_singular_left_data():
    h = paley_quaternary_donor(5).tolist()
    u,v = [r[2:] for r in h[2:4]], [r[2:] for r in h[4:]]
    with pytest.raises(ValueError,match="disjoint"):
        join_with_bank_column_phases([r[:2] for r in h],(2,3),u,(3,5),v)
    with pytest.raises(ValueError):
        join_with_bank_column_phases([r[:2] for r in h],(0,1),u,(2,5),v)


def test_all_four_donor_column_gauges_propagate_through_two_steps():
    def twisted(donors):
        return tuple(tuple(tuple((a+j*g+(g+1)*(j//2)+g) % 4 for j,a in enumerate(row))
                           for row in donor) for g,donor in enumerate(donors))
    six = twisted(SIX)
    first = transfer_with_bank_column_phases(FOUR,USED4,six,USED6)
    assert first.relative_phase_count == 1
    _check_result(first)
    second = transfer_with_bank_column_phases(first.new_donors,first.new_selected,twisted(EIGHT),USED8)
    assert second.relative_phase_count == 1
    _check_result(second)
    for result,donors in ((first,six),(second,twisted(EIGHT))):
        for g,bank in enumerate(donors):
            phases = result.donor_column_phases[g]
            replay = tuple(tuple((e+x)%4 for e,x in zip(row,phases)) for row in bank)
            assert replay == result.new_donors[g]

    mismatched = list(USED6)
    mismatched[1] = (1,2,0,3)
    assert transfer_with_bank_column_phases(FOUR,USED4,SIX,mismatched) is None
