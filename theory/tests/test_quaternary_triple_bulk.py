"""Exact Gram checks for 48-column blocks with heterogeneous inner row choices."""

from itertools import combinations_with_replacement, product

import numpy as np
import pytest

from theory.code.quaternary_triple_bulk import (
    _JOINED_WITNESSES, _atom_complements, _joined_complements, _marked_block,
    _paired_atoms, _paired_marked_block, _paired_packet, _parity_atoms,
    append_triple_bulk_slabs,
)
from theory.code.quaternary_triple_extension import _LOCAL_DONORS, _local_profiles


def walsh(n):
    return np.array([[2*((i & j).bit_count() % 2) for j in range(n)] for i in range(n)])


def gaussian_gram(x, y):
    x, y = np.asarray(x) % 4, np.asarray(y) % 4
    re, im = (np.array(axis)[x] for axis in ((1, 0, -1, 0), (0, 1, 0, -1)))
    v, w = (np.array(axis)[y] for axis in ((1, 0, -1, 0), (0, 1, 0, -1)))
    return re @ v.T + im @ w.T, im @ v.T - re @ w.T


def assert_frame(rows):
    rows = np.asarray(rows)
    re, im = gaussian_gram(rows, rows)
    np.testing.assert_array_equal(re, rows.shape[1]*np.eye(len(rows), dtype=int))
    assert not im.any()


def native(profile):
    j = np.repeat(np.arange(16), profile)
    rng = np.random.default_rng(321)
    rng.shuffle(j)
    return (np.stack([np.zeros_like(j), j//4, j % 4])
            + rng.integers(4, size=len(j)) + np.arange(3)[:, None]) % 4


def test_every_atomic_sink_and_its_homogeneous_packets():
    assert set(_atom_complements()) == set(_local_profiles())
    for atom in _local_profiles():
        labels, block = _marked_block(atom)
        h = len(labels)
        assert block.shape == (12, 48)
        assert_frame(block)
        original = np.stack([np.zeros_like(labels), labels//4, labels % 4])
        assert not np.any(gaussian_gram(original, block[:, :h]))
        for start in range(h, 48, h):
            assert not np.any(gaussian_gram(np.zeros((1, h), dtype=int), block[:, start:start+h]))


def test_partial_and_full_heights_with_repeated_slab_rows_and_scrambled_columns():
    counts = (0, 2, 0, 3, 1, 156, 0, 158, 0, 1, 4, 0, 3, 157, 0, 155)
    assert sorted(map(sum, _parity_atoms(counts))) == [4, 6, 6, 8]
    prefix = native(counts)
    u, s = walsh(8), walsh(128)
    outer = (u + np.arange(8)[:, None] + 3*np.arange(8)) % 4
    for k in (95, 96):
        index = np.arange(k)
        first = s[1+index//2]
        second = (first+2*(index[:, None] % 2)) % 4
        assert (first[0] == first[1]).all()
        slabs = []
        for phase, frame in enumerate((first, second), 1):
            gauge = (np.arange(128)+phase) % 4
            slabs.append(((frame+gauge) % 4, gauge))
        family = append_triple_bulk_slabs(prefix, outer, slabs)
        assert family is not None and len(family.blocks) == 1
        protected, = family.blocks
        assert len(protected) == 256 and len(set(protected)) == 256
        rows = np.asarray(family.base_rows)
        assert_frame(np.vstack([prefix, rows]))
        assert_frame(rows[:, protected])
        assert not np.any(gaussian_gram(prefix[:, protected], rows[:, protected]))
        # These restricted Grams certify all 4^k independent rotations.
        rotated = [family.row(i, [(i + i//3) % 4]) for i in range(k)]
        assert_frame(np.vstack([prefix, rotated]))
        for p in range(k):
            assert len({tuple((np.asarray(family.row(p, [a])) - family.row(p, [a])[0]) % 4)
                        for a in range(4)}) == 4


def test_six_atom_at_odd_index_and_finite_placement_rejection():
    atoms = list(_local_profiles())
    four = next(a for a in atoms if sum(a) == 4)
    six = next(a for a in atoms if sum(a) == 6)
    counts = [24*x + y for x, y in zip(four, six)]
    assert sum(counts) == 102
    donor = np.array([list(map(int, word)) for word in _LOCAL_DONORS[2]])
    result = append_triple_bulk_slabs(native(counts), walsh(2), [(donor[:4], donor[4])])
    assert_frame(np.vstack([native(counts), result.base_rows]))
    for phases in product(range(4), repeat=4):
        assert_frame(np.vstack([native(counts), [result.row(i, [p]) for i, p in enumerate(phases)]]))
    bad_fit = native([28*x for x in four])
    slab = walsh(64)
    assert append_triple_bulk_slabs(bad_fit, [[0]], [(slab[:3], slab[3])]) is None
    with pytest.raises(ValueError, match="perpendicular"):
        append_triple_bulk_slabs(bad_fit, [[0]], [(slab[:3], slab[1])])
    with pytest.raises(ValueError, match="orthogonal"):
        append_triple_bulk_slabs(bad_fit, [[0]], [([slab[0], slab[0]], slab[3])])


def test_every_joined_profile_has_an_exact_local_frame():
    by_width = {h: [a for a in _local_profiles() if sum(a) == h] for h in (4, 6, 8)}
    mixed = list(product(by_width[4], by_width[6])) + list(product(by_width[4], by_width[8]))
    mixed.extend(combinations_with_replacement(by_width[4], 3))
    expected = {tuple(map(sum, zip(*packet))) for packet in mixed}
    assert len(_JOINED_WITNESSES) == 29
    assert set(_joined_complements()) == expected
    assert sum(sum(p) == 10 for p in expected) == 352
    assert sum(sum(p) == 12 for p in expected) == 912
    cases = list(_joined_complements().items())
    cases += [(tuple(map(sum, zip(x,y))), _paired_packet((x,y)))
              for x,y in combinations_with_replacement(by_width[4], 2)]
    for profile, (labels, extra) in cases:
        np.testing.assert_array_equal(np.bincount(labels, minlength=16), profile)
        original = np.stack([np.zeros_like(labels), labels//4, labels % 4])
        assert len(extra) >= len(labels)//2
        assert_frame(np.vstack([original, extra]))


def test_paired_atoms_borrow_only_available_sites_and_saturate_half_the_bulk():
    four, six, eight = (next(a for a in _local_profiles() if sum(a) == h) for h in (4,6,8))
    for packet in ((six,), (eight,), (four,four), (four,six), (four,eight), (four,)*3):
        labels, block = _paired_marked_block(packet)
        assert block.shape == (120,240)
        assert_frame(block)
        original = np.stack([np.zeros_like(labels), labels//4, labels % 4])
        h = len(labels)
        assert not np.any(gaussian_gram(original, block[:, :h]))
        for j in range(h, 240, h):
            assert not np.any(gaussian_gram(np.zeros((1,h),dtype=int), block[:, j:j+h]))
    assert _paired_atoms(four) is None
    for other in (four,six,eight):
        profile = tuple(x+2*y for x,y in zip(four,other))
        packets = _paired_atoms(profile)
        used = np.sum([atom for packet in packets for atom in packet],axis=0)
        assert (used <= profile).all()
        assert not ((profile-used) % 2).any()
        assert all(sum(map(sum, packet)) in (6,8,10,12) for packet in packets)


def test_two_hundred_forty_site_bulk_with_a_phased_prescribed_triple():
    four, six = (next(a for a in _local_profiles() if sum(a) == h) for h in (4,6))
    counts = tuple(159*x + y for x,y in zip(four,six))
    # 642 = 2*240 + 162. Reserve three 54-site equal-type panels; their
    # rows need only be orthogonal on their union.
    prefix = native(counts)
    from theory.code.quaternary_matching_extension import _paley_residual
    donor = np.array(_paley_residual(54,54))
    slabs = [(donor[:-1],donor[-1]) for _ in range(3)]
    family = append_triple_bulk_slabs(prefix, walsh(2), slabs, paired_atoms=True)
    assert family is not None
    rows = np.array(family.base_rows)
    assert len(rows) == 53
    assert_frame(np.vstack([prefix, rows]))
    protected, = family.blocks
    assert_frame(rows[:, protected])
    assert not np.any(gaussian_gram(prefix[:, protected], rows[:, protected]))
    selected = [family.row(i, [(3*i+1) % 4]) for i in range(len(rows))]
    assert_frame(np.vstack([prefix, selected]))


def test_public_quarter_width_planner_and_all_independent_panel_phases():
    from theory.code.quaternary_matching_extension import extend_quaternary_triple
    four, six = (next(a for a in _local_profiles() if sum(a) == h) for h in (4,6))
    prefix = native(tuple(277*x+3*y for x,y in zip(four,six)))
    family = extend_quaternary_triple(prefix)
    rows = np.array(family.base_rows)
    k, n = rows.shape
    assert (k,n,family.panel_width,family.positions_per_panel) == (240,1126,38,16)
    protected, = family.blocks
    panels = np.array(protected).reshape(17,38)
    bulk = np.setdiff1d(np.arange(n), protected)
    assert len(bulk) == 480
    assert_frame(rows[:, bulk])
    assert not np.any(gaussian_gram(prefix[:,bulk], rows[:,bulk]))
    groups = np.arange(k)//16
    for j, panel in enumerate(panels):
        part = rows[:,panel]
        gram_re, gram_im = gaussian_gram(part, part)
        different_group = groups[:,None] != groups
        assert not gram_re[different_group].any()
        assert not gram_im[different_group].any()
        assert not np.any(gaussian_gram(prefix[:,panel], part))
        own_group = rows[groups == j]
        if len(own_group):
            assert_frame(own_group[:,panel])
            assert_frame(own_group[:,panels[np.arange(17) != j].ravel()])
    # The separate Grams above cover every joint choice of the 16 variants.
    selected = [family.row_with_panel_phases(i, i % 4, (i//4) % 4) for i in range(k)]
    assert_frame(np.vstack([prefix, selected]))
    for i in (0,16,k-1):
        variants = [family.row_with_panel_phases(i,a,b) for a,b in product(range(4), repeat=2)]
        assert len({tuple((np.array(row)-row[0]) % 4) for row in variants}) == 16
        assert family.row_with_panel_phases(i,2,2) == family.row(i,[2])
