from itertools import combinations_with_replacement, product
from math import gcd

import numpy as np

from theory.code.quaternary_matching_extension import extend_quaternary_triple
from theory.code.quaternary_triple_extension import _LOCAL_DONORS, _local_profiles
from theory.code.quaternary_triple_quadruples import (
    BLOCK_HEIGHT, BLOCK_WIDTH, PADDED_HEIGHT, PADDED_WIDTH, PANEL_COUNTS,
    _enlarged_complements, _packet_rows, _padded_packets, _quadruple_packets,
    _real_fixed_row, _sites_for_blocks,
)
from theory.tests.test_quaternary_triple_bulk import assert_frame, gaussian_gram


def test_further_rows_for_every_join_of_native_profiles():
    by_width = {h:[a for a in _local_profiles() if sum(a)==h] for h in (4,6,8)}
    joined = (list(product(by_width[4],by_width[8])) + list(product(by_width[6],by_width[8]))
              + [(a,)*3 for a in by_width[4]+by_width[6]])
    harder = joined + [(a,b,b) for a,b in product(by_width[4],repeat=2)]
    harder.extend((a,)*3 for a in by_width[8])
    assert set(_enlarged_complements()) == {tuple(map(sum,zip(*p))) for p in harder}
    joined.extend(product(by_width[4],by_width[6]))
    for h in (4,6):
        joined.extend(combinations_with_replacement(by_width[h],2))
    joined.extend((a,) for a in by_width[8])
    for packet in joined:
        labels, extras = _packet_rows(packet)
        assert 8*len(extras) >= 5*len(labels)
        np.testing.assert_array_equal(np.bincount(labels,minlength=16), list(map(sum,zip(*packet))))
        native = np.stack([np.zeros_like(labels),labels//4,labels%4])
        assert_frame(np.vstack([native,extras]))
    rich = (harder + list(product(by_width[4],by_width[6]))
            + list(combinations_with_replacement(by_width[6],2))
            + list(combinations_with_replacement(by_width[8],2))
            + [(a,)*4 for a in by_width[4]])
    for packet in rich:
        labels,extras = _packet_rows(packet)
        assert 3*len(extras) >= 2*len(labels)
        np.testing.assert_array_equal(np.bincount(labels,minlength=16),list(map(sum,zip(*packet))))
        native = np.stack([np.zeros_like(labels),labels//4,labels%4])
        assert_frame(np.vstack([native,extras]))


def test_grouping_with_four_spares_keeps_each_multiplicity_available():
    atoms = [next(a for a in _local_profiles() if sum(a)==h) for h in (4,6,8)]
    for choices in product(range(8),repeat=3):
        if max(choices)<4:
            continue
        counts = np.array(choices) @ np.array(atoms)
        packets = _quadruple_packets(tuple(map(int,counts)))
        assert packets is not None
        taken = sum((np.array(a) for packet in packets for a in packet),np.zeros(16,dtype=int))
        assert (taken<=counts).all() and not ((counts-taken)%4).any()
        for p in packets:
            assert len(p) <= 3
            if len(p)==3:
                assert p[0] == p[1] == p[2]


def test_prime_classes_and_all_fixed_block_orders():
    for n in range(0,210,2):
        assert any(gcd(q,210)==gcd(n-q,210)==1 and 4*(q+30)<7*q for q in PANEL_COUNTS)
    for h,extra in ((4,3),(8,5),(10,7),(12,8),(14,9),(18,12)):
        width = BLOCK_WIDTH//h
        assert width*extra >= BLOCK_HEIGHT
        indices = (0,1,width//3,width//2,width-1)
        assert_frame([_real_fixed_row(width,j) for j in indices])
    for h,extra in ((4,3),(10,7),(12,8),(14,10),(16,13),(18,12),(24,16)):
        width=PADDED_WIDTH//h
        assert width*extra >= PADDED_HEIGHT
        assert_frame([_real_fixed_row(width,j) for j in (0,1,width//3,width//2,width-1)])


def test_padded_packets_respect_every_native_count():
    atoms = [next(a for a in _local_profiles() if sum(a)==h) for h in (4,6,8)]
    for fixed in range(3):
        for residues in product(range(4),repeat=3):
            amounts=np.array(residues)
            amounts[fixed] += 48
            counts=amounts @ np.array(atoms)
            packets=_padded_packets(tuple(map(int,counts)))
            assert packets is not None
            used=sum((np.array(a) for p in packets for a in p),np.zeros(16,dtype=int))
            assert (used<=counts).all() and not ((counts-used)%4).any()
            for p in packets:
                labels,extra=_packet_rows(p)
                assert 3*len(extra)>=2*len(labels)


def native(fours,sixes):
    rows = np.array([list(map(int,_LOCAL_DONORS[0][j]*fours+_LOCAL_DONORS[2][j]*sixes))
                     for j in range(3)],dtype=np.int8)
    rng = np.random.default_rng(922)
    columns = rng.permutation(rows.shape[1])
    return (rows[:,columns]+rng.integers(4,size=rows.shape[1])+np.arange(3)[:,None])%4


def test_even_half_panel_and_two_odd_half_markers_share_a_bin():
    # One rare four-column atom and many copies of the same six-column
    # atom require borrowing four sixes. The two markers have widths 10,18.
    frame = native(1,11120)
    sites, panels, markers = _sites_for_blocks(frame,4,41,644)
    assert sorted(rows.shape[1] for rows in markers)==[10,18]
    assert sorted([*sites.ravel(),*panels.ravel()])==list(range(frame.shape[1]))
    types = 4*((frame[1]-frame[0])%4)+(frame[2]-frame[0])%4
    for group, words in zip(sites,markers):
        h = words.shape[1]
        placed = types[group[h:]].reshape(-1,h)
        assert (placed==placed[:,:1]).all()
    assert types[sites[0,markers[0].shape[1]]] == types[sites[1,markers[1].shape[1]]]
    for ordinary in sites[len(markers):]:
        placed=types[ordinary].reshape(-1,4)
        assert (placed==placed[:,:1]).all()


def test_public_indexed_rows_above_one_quarter_and_both_rotations():
    native_rows = native(11613,5)
    family = extend_quaternary_triple(native_rows)
    count,n = len(family.base_rows),native_rows.shape[1]
    assert (count,n,family.panel_width,family.positions_per_panel)==(12600,46482,642,320)
    assert 4*count > n
    positions = (0,1,39,40,319,320,6239,6299,6300,6320,12599)
    chosen = [family.row_with_panel_phases(j,j%4,(j//4)%4) for j in positions]
    assert_frame(np.vstack([native_rows,chosen]))
    baseline = np.array([family.base_rows[j] for j in positions])
    panels = np.array(family.blocks[0]).reshape(41,642)
    bulk = np.setdiff1d(np.arange(n),panels)
    assert_frame(baseline[:,bulk])
    assert not np.any(gaussian_gram(native_rows[:,bulk],baseline[:,bulk]))
    groups = np.array(positions)//40
    for j,panel in enumerate(panels):
        cut = baseline[:,panel]
        r,i = gaussian_gram(cut,cut)
        distinct = groups[:,None] != groups
        assert not r[distinct].any() and not i[distinct].any()
        assert not np.any(gaussian_gram(native_rows[:,panel],cut))
    assert family.base_rows[-1] == family.base_rows[count-1]


def test_public_padded_recipe_exceeds_five_eighteenths_on_an_odd_index():
    native_rows=native(23424,1)
    family=extend_quaternary_triple(native_rows)
    k,n=len(family.base_rows),native_rows.shape[1]
    assert (k,n,family.panel_width)==(26240,93702,1302)
    assert 18*k>5*n
    positions=(0,1,39,40,639,640,13439,13440,k-1)
    chosen=[family.row_with_panel_phases(j,j%4,(j//4)%4) for j in positions]
    assert_frame(np.vstack([native_rows,chosen]))
