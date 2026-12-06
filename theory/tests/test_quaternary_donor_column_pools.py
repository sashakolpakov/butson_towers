"""Compare the free-column catalogue and the terminal transfer against raw words."""

from fractions import Fraction
from itertools import combinations, product

import pytest

from theory.code.quaternary_donor_column_pools import DonorColumnPools
from theory.code.quaternary_panel_column_phases import transfer_with_bank_column_phases
from theory.tests.test_quaternary_four_bank_transfer import (
    FOUR, SIX, EIGHT, USED4, USED6, USED8, TEN, GROUPS10, _check_result, _check_square,
)


def _line(word):
    return tuple((x-word[0])%4 for x in word) if word else ()


def _perp(a,b):
    counts = [0]*4
    for x,y in zip(a,b):
        counts[(x-y)%4] += 1
    return counts[0]==counts[2] and counts[1]==counts[3]


def _scramble(donors):
    return tuple(tuple(tuple((r[(j+g)%len(r)]+g*j)%4 for j in range(len(r)))
                       for r in donor) for g,donor in enumerate(donors))


def test_exhaustive_catalogue_at_six_with_an_empty_bank():
    # Two selected parallel real sign directions in different old donors
    # make a tight two-row panel. Give each future bank an order-four
    # donor. One of the two-pivot groups can be empty in this example.
    h2 = ((0,0),(0,2))
    h4 = tuple(tuple((j*k)%4 for k in range(4)) for j in range(4))
    p = DonorColumnPools((h2,)*4, ((0,1),(),(),()), (h4,)*4, ((),(0,1),(0,2),(0,3)))
    possible = set()
    for tail in product(range(4),repeat=5):
        word = (0,)+tail
        if all(_perp(col,word) for col in zip(*p.left)) and all(
                _line(tuple(word[i] for i in ids)) in table for ids,table in zip(p.positions,p.types)):
            possible.add(word)
    assert possible == {_line(col) for col in p.columns}
    assert len(possible) == len(p.columns)


@pytest.mark.parametrize("old,used,new,proposed",[(FOUR,USED4,SIX,USED6),(SIX,USED6,EIGHT,USED8)])
def test_unknown_relative_permutations_escape_the_fixed_column_failure(old,used,new,proposed):
    donors = _scramble(new)
    assert transfer_with_bank_column_phases(old,used,donors,proposed) is None
    p = DonorColumnPools(old,used,donors,proposed)
    result = p.find_transfer()
    _check_result(result)
    t = len(p.left[0])
    assert tuple(row[:t] for row in result.square)==p.left
    # Independently test that every returned donor column comes from one
    # distinct input donor column, up to its own fourth-root phase.
    for a,b in zip(donors,result.new_donors):
        assert sorted(map(_line,zip(*a))) == sorted(map(_line,zip(*b)))
    physical = tuple(zip(*result.square))[t:]
    required = tuple(tuple((v+i+1)%4 for v in col) for i,col in enumerate(reversed(physical[-2:])))
    anchored = p.find_transfer(required)
    _check_result(anchored)
    assert tuple(zip(*anchored.square))[t:t+2]==required


def test_independent_pools_reach_terminal_height_and_preserve_the_left_panel():
    p = DonorColumnPools(FOUR,USED4,SIX,USED6)
    assert p.quarter_certificate(pin_one=False) is None
    cert,n_redraws,found = p.sample_square(seed=73)
    assert cert.fixed_position is not None and len(cert.positions)==3
    assert sum(len(s)>1 for s in cert.domains)==2
    assert all(s==0 for s in cert.expected_conflicts) and n_redraws==0
    # Check every combination in the certified two-by-two product.
    for trial in product(*cert.domains):
        assert all(_perp(p.columns[i],p.columns[j]) for i,j in combinations(trial,2))
    _check_square(found.square)
    assert [r[:4] for r in found.square]==list(p.left)
    assert len(p.find_square().chosen)>=p.width-3


def test_all_four_terminal_suffix_lengths_and_invalid_inputs():
    p = DonorColumnPools(FOUR,USED4,SIX,USED6)
    known = tuple(TEN[i] for ids in GROUPS10 for i in ids)
    columns = tuple(zip(*known))[4:]
    idx = {_line(col):i for i,col in enumerate(p.columns)}
    chosen = tuple(idx[_line(col)] for col in columns)
    for d in range(4):
        answer = p.finish(chosen[:6-d])
        _check_result(answer.transfer)
    with pytest.raises(ValueError,match="distinct"):
        p.finish((chosen[0],)*5)
    with pytest.raises(ValueError,match="perpendicular|orthogonal"):
        p.find_transfer([next(zip(*p.left))])
    with pytest.raises(ValueError,match="indices"):
        DonorColumnPools(FOUR,USED4,SIX,((8,),)+USED6[1:])


def test_failure_can_exclude_transfers_with_these_fixed_rows():
    labels = list(USED6)
    labels[1] = (1,2,0,3)
    p = DonorColumnPools(FOUR,USED4,SIX,labels)
    width = p.width
    # Exhaust all choices independently on the small candidate set.
    exact = False
    for picked in combinations(range(len(p.columns)),width):
        if all(_perp(p.columns[i],p.columns[j]) for i,j in combinations(picked,2)) and all(
                sorted(p.patterns[i][g] for i in picked) ==
                sorted(pattern for pattern,ids in table.items() for _ in ids)
                for g,table in enumerate(p.types)):
            exact = True
            break
    assert bool(p.find_transfer())==exact


def test_supplied_anchors_recover_unknown_row_labels_and_phases_in_the_actual_transfer():
    from theory.code.quaternary_donor_anchors import separating_donor_columns
    from theory.code.quaternary_donor_column_pools import transfer_from_anchor_columns
    from theory.tests.test_quaternary_four_bank_transfer import FOURTEEN

    w = 8
    positions = separating_donor_columns(EIGHT)
    anchors = tuple(tuple(FOURTEEN[i][6+j] for i in range(14)) for j in positions)
    # Keep the physical anchor column labels available in this regression,
    # and hide every matched donor row but one per nonempty bank.
    twisted = tuple(tuple(tuple((x+r+g+1)%4 for x in reversed(row))
                          for r,row in enumerate(reversed(donor))) for g,donor in enumerate(EIGHT))
    pinned = tuple((w-1-ids[0],)+(None,)*(len(ids)-1) for ids in USED8)
    columns = (tuple(w-1-j for j in positions),)*4
    result = transfer_from_anchor_columns(SIX,USED6,twisted,anchors,new_selected=pinned,
                                          anchor_columns=columns,require_separating=True)
    _check_result(result)
    assert tuple(zip(*result.square))[6:6+len(anchors)]==anchors
    assert result.new_selected==tuple(tuple(w-1-i for i in ids) for ids in USED8)


def test_linear_gram_and_type_counts_recover_every_feasible_projective_set():
    for old,used,new,proposed,dimension in ((FOUR,USED4,SIX,USED6,1),(SIX,USED6,EIGHT,USED8,0)):
        p = DonorColumnPools(old,used,new,proposed)
        report = p.column_weight_certificate()
        assert report.dimension==dimension and not report.excludes_transfer
        assert (report.transfer is None)==bool(dimension)
        expected = set()
        for state in combinations(range(len(p.columns)),p.width):
            if any(not _perp(p.columns[i],p.columns[j]) for i,j in combinations(state,2)):
                continue
            if all(sorted(p.patterns[i][g] for i in state) ==
                   sorted(pattern for pattern,ids in table.items() for _ in ids)
                   for g,table in enumerate(p.types)):
                expected.add(frozenset(_line(p.columns[i]) for i in state))
        actual = set()
        for transfer in p.iter_weight_transfers():
            _check_result(transfer)
            actual.add(frozenset(map(_line,tuple(zip(*transfer.square))[len(old[0]):])))
        assert len(expected)==2**dimension and actual==expected


def test_nonnegative_vertex_and_two_superfluous_positive_candidates():
    for old, used, new, proposed in ((FOUR, USED4, SIX, USED6), (SIX, USED6, EIGHT, USED8)):
        pool = DonorColumnPools(old, used, _scramble(new), proposed)
        cert = pool.fractional_weight_certificate()
        _check_result(cert.transfer)
        assert cert.outside_mass == 0 and sum(cert.weights) == pool.width
        selected = [i for i, weight in enumerate(cert.weights) if weight == 1]
        assert len(selected) == pool.width
        extra = [i for i, weight in enumerate(cert.weights) if not weight][:2]
        indices = selected + extra
        pool.columns = tuple(pool.columns[i] for i in indices)
        pool.patterns = tuple(pool.patterns[i] for i in indices)
        restricted = pool.fractional_weight_certificate()
        assert restricted.weights == (1,) * pool.width + (0,) * len(extra)
        _check_result(restricted.transfer)

    labels = list(USED6)
    labels[1] = (1, 2, 0, 3)
    assert DonorColumnPools(FOUR, USED4, SIX, labels).fractional_weight_certificate() is None


def test_finishing_genuine_fractional_weights_preserves_all_unit_lines():
    pool = DonorColumnPools(FOUR, USED4, SIX, USED6)
    t = len(FOUR[0])
    supports = [{_line(col) for col in tuple(zip(*transfer.square))[t:]}
                for transfer in pool.iter_weight_transfers()]
    assert len(supports) == 2
    weights = tuple(Fraction(sum(_line(col) in support for support in supports), 2)
                    for col in pool.columns)
    assert Fraction(1, 2) in weights
    result = pool.transfer_from_unit_weights(weights)
    _check_result(result)
    assert {_line(col) for col in tuple(zip(*result.square))[t:]} in supports
    _check_result(pool.transfer_from_unit_weights())
    with pytest.raises(ValueError, match="donor counts"):
        pool.transfer_from_unit_weights([0] * len(pool.columns))


def test_fractional_vertex_needs_columns_outside_its_positive_support():
    h = ((0, 0), (0, 2))
    phased = ((0, 1), (0, 3))
    fourier = tuple(tuple(i*j % 4 for j in range(4)) for i in range(4))
    shifted = (fourier[0], tuple((x+1) % 4 for x in fourier[2]), fourier[1], fourier[3])
    p = DonorColumnPools((h,h,phased,h), ((0,), (1,), (), ()), (fourier,fourier,shifted,fourier),
                         ((0,), (0,), (0,1), (0,1)))
    # Specify the fractional point itself so this control is independent of
    # pivot choices made by the LP solver.
    positive = (0, 2, 4, 6, 10, 11, 12, 15)
    weights = [Fraction(1, 2) if j in positive else Fraction(0) for j in range(len(p.columns))]
    target = [sorted(pattern for pattern, ids in table.items() for _ in ids) for table in p.types]
    for chosen in combinations(positive, 4):
        if all(_perp(p.columns[i], p.columns[j]) for i,j in combinations(chosen,2)):
            assert any(sorted(p.patterns[i][g] for i in chosen) != target[g] for g in range(4))
    result = p.transfer_from_unit_weights(weights)
    _check_result(result)
    supported = {_line(p.columns[i]) for i in positive}
    assert any(_line(col) not in supported for col in tuple(zip(*result.square))[2:])
