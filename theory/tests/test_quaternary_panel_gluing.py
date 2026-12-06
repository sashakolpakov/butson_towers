from itertools import combinations, product

import pytest

from theory.code.quaternary_panel_gluing import (
    _phase_assignment, complete_quaternary_panel_group, glue_quaternary_panels,
)


H10 = tuple(tuple(map(int, row)) for row in (
    "0000000000", "0002231123", "0020123220", "0021302312", "0113223002",
    "0202033211", "0211021333", "0230102132", "0233211310", "0322310131"))


def orthogonal(square):
    for x, y in combinations(square, 2):
        counts = [0] * 4
        for a, b in zip(x, y):
            counts[(a-b) % 4] += 1
        if counts[0] != counts[2] or counts[1] != counts[3]:
            return False
    return True


def test_glue_known_panels_with_unrelated_input_phases():
    left = [row[:4] for row in H10]
    right = [tuple((x + i*i + i//2) % 4 for x in row[4:]) for i, row in enumerate(H10)]
    result = glue_quaternary_panels(left, right, max_repairs=0)
    assert result.left_preserved and result.repaired_indices == ()
    assert orthogonal(result.square)
    assert [row[:4] for row in result.square] == left


@pytest.mark.parametrize("changed", [(2,), (2, 4), (2, 4, 8)])
def test_recover_omitted_right_rows_with_left_panel_fixed(changed):
    left, right = [row[:4] for row in H10], [row[4:] for row in H10]
    for i in changed:
        right[i] = (0,) * 6
    assert glue_quaternary_panels(left, right, max_repairs=len(changed)-1) is None
    result = glue_quaternary_panels(left, right, max_repairs=len(changed))
    assert set(result.repaired_indices) == set(changed)
    assert result.left_preserved and orthogonal(result.square)


def test_inconsistent_cycle_certificate_matches_exhaustive_phase_search():
    edge_list = [(0, 1, 2), (1, 2, 0), (2, 3, 1), (3, 1, 0), (3, 4, 3)]
    edges = [[] for _ in range(5)]
    for i, j, step in edge_list:
        edges[i].append((j, step))
        edges[j].append((i, -step))
    for size in range(6):
        for removed in combinations(range(5), size):
            active = [(i, j, u) for i, j, u in edge_list if i not in removed and j not in removed]
            expected = any(all((ph[j]-ph[i]) % 4 == u for i, j, u in active)
                           for ph in product(range(4), repeat=5))
            phases, cycle = _phase_assignment(edges, [], set(removed))
            assert (phases is not None) == expected
            if not expected:
                assert set(cycle) == {1, 2, 3}


def test_unrepairable_and_malformed_pairs():
    assert glue_quaternary_panels([(0, 0)]*6, [(0,)*4]*6) is None
    with pytest.raises(ValueError):
        glue_quaternary_panels([(0,)]*6, [(0,)]*6)
    with pytest.raises(ValueError):
        glue_quaternary_panels([(0, 0)]*6, [(0,)*4]*6, max_repairs=4)


@pytest.mark.parametrize("missing", [range(4), range(6)])
def test_fill_one_or_two_complete_groups_from_only_the_other_rows(missing):
    from theory.tests.test_quaternary_four_bank_profiles import ORDER_FOURTEEN

    source = tuple(tuple(map(int, row)) for row in ORDER_FOURTEEN)
    left = [row[:6] for row in source]
    # The first four rows use one bank. The next two use a different bank.
    # For six deletions the square left minor is invertible and nonorthogonal.
    right = [None if i in missing else tuple((v + i % 3) % 4 for v in row[6:])
             for i, row in enumerate(source)]
    filled = complete_quaternary_panel_group(left, right)
    assert filled is not None and orthogonal(filled)
    assert [row[:6] for row in filled] == left
    for i in set(range(14))-set(missing):
        assert len({(a-b) % 4 for a,b in zip(right[i], filled[i][6:])}) == 1


def test_group_recovery_requires_valid_left_input_and_consistent_right_rows():
    left = [row[:4] for row in H10]
    compatible = [row[4:] for row in H10]
    incompatible = [None, *((0,) * 6 for _ in range(9))]
    assert complete_quaternary_panel_group(left, incompatible) is None
    with pytest.raises(ValueError, match="orthogonal"):
        complete_quaternary_panel_group([left[0]]*10, incompatible)
    with pytest.raises(ValueError, match="independent"):
        complete_quaternary_panel_group(left, [None]*5 + compatible[5:])
    with pytest.raises(ValueError, match="group label"):
        glue_quaternary_panels(left, compatible, repair_groups=[0])


def test_fixed_assignment_can_fail_while_a_right_column_repair_preserves_the_left():
    left = [tuple(map(int, word)) for word in ("00","02","03","01","02","00")]
    right = [None, None, *(tuple(map(int, word)) for word in ("3333","1320","3110","2201"))]
    assert complete_quaternary_panel_group(left, right) is None
    result = complete_quaternary_panel_group(left, right, repair_columns=True)
    assert orthogonal(result)
    assert [row[:2] for row in result] == left


def test_congruence_recovers_nontrivial_phases_on_separate_components():
    # In the two-column right panel the (1,1) and (1,-1) rows form
    # two components. Giving the second component an extra i forces
    # zeroes in the missing rows until its relative phase is corrected.
    left = [row[2:] for row in H10]
    given = []
    for row in H10:
        a,b = row[:2]
        ratio = (b-a) % 4
        if ratio in (0,2):
            turn = ratio//2
            given.append(((a+turn) % 4, (b+turn) % 4))
        else:
            given.append(None)
    assert given.count(None) == 2
    result = complete_quaternary_panel_group(left, given)
    assert result is not None and orthogonal(result)
    assert [r[:8] for r in result] == left
    phases = {0:set(), 2:set()}
    for row, old in zip(result, given):
        if old is not None:
            differences = {(a-b) % 4 for a,b in zip(row[8:],old)}
            assert len(differences) == 1
            phases[(old[1]-old[0]) % 4].update(differences)
    assert phases[0] == {0}
    assert phases[2] in ({1},{3})


def test_public_pair_repair_on_four_nonflat_columns():
    # Tensor the order-six arithmetic obstruction with the order-two
    # Walsh square. The width is now twelve, with four defective right
    # columns. The at-most-three completion branch cannot apply.
    left6 = [tuple(map(int,s)) for s in ("00","02","03","01","02","00")]
    right6 = [None,None,*(tuple(map(int,s)) for s in ("3333","1320","3110","2201"))]
    left, given = [], []
    for turn in (0,2):
        for a,b in zip(left6,right6):
            left.append(a + tuple((e+turn) % 4 for e in a))
            given.append(None if b is None else b + tuple((e+turn) % 4 for e in b))
    assert complete_quaternary_panel_group(left,given) is None
    result = complete_quaternary_panel_group(left,given,repair_columns=True)
    assert result is not None and orthogonal(result)
    assert [r[:4] for r in result] == left
