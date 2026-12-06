from itertools import combinations, product

import numpy as np

from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def hadamard12():
    field = np.arange(11)
    signs = np.full(11, -1, dtype=np.int32)
    signs[field[1:]**2 % 11] = 1
    matrix = np.ones((12,12), dtype=np.int32)
    matrix[1:,1:] = signs[(field[:,None]-field[None,:]) % 11]
    assert np.array_equal(matrix @ matrix.T, 12*np.eye(12, dtype=int))
    return matrix


def test_three_independent_pools_at_width_3498():
    # Two partial sizes 8 and 6, and 96 sites in each variable outer block.
    prime = 1193
    c = np.array([1,0,-1,0], dtype=np.int32)[paley_quaternary_donor(prime)]
    axes = [1,2,3]
    signs = [1,-1,-1]
    raw = c[:,axes].copy()
    raw[axes, range(3)] = signs
    gauge = raw[:,0].copy()
    heads = raw*gauge[:,None]
    c = gauge[:,None]*c*gauge
    mu = gauge[axes]
    outer = inner = hadamard12()
    walsh = np.array([[(-1)**((i&j).bit_count()) for j in range(8)]
                      for i in range(8)], dtype=np.int32)
    assert np.array_equal(walsh @ walsh.T, 8*np.eye(8, dtype=int))
    donor = np.kron(outer,np.kron(inner,walsh))
    h = len(donor)
    markers = [0,1,2]
    native_type = (heads[:,1] < 0).astype(int) + 2*(heads[:,2] < 0)
    donor_type = (donor[:,1] < 0).astype(int) + 2*(donor[:,2] < 0)
    assert native_type[axes].tolist() == [0,1,2]
    assert np.bincount(native_type).tolist() == [298,299,299,298]

    # Anchors have distinct U- and Walsh labels, with 3 a spare U label.
    anchors = [8*i+i for i in range(3)]
    eligible = [j for j in range(h) if (j//8)%12 >= 4 and j%8 >= 3]
    order = np.empty(len(c), dtype=int)
    lower = list(anchors)
    order[h:h+3] = axes
    for label in range(4):
        upper = np.flatnonzero(donor_type == label)
        available = [j for j in np.flatnonzero(native_type == label) if j not in axes]
        order[upper] = available[:len(upper)]
        rem = available[len(upper):]
        start = h+len(lower)
        order[start:start+len(rem)] = rem
        choices = [j for j in eligible if donor_type[j] == label]
        assert len(choices) >= len(rem)
        lower.extend(choices[:len(rem)])
    assert len(set(order)) == len(c) and len(set(lower)) == len(lower)
    c = c[np.ix_(order,order)]
    heads = heads[order]
    k = donor[lower]
    b = np.block([[donor,donor],[k,-k]])
    assert np.array_equal(b[:,:h][:,markers],heads)
    native_re = np.hstack([c,b])
    native_im = np.zeros_like(native_re)
    np.fill_diagonal(native_im,1)
    assert native_re.shape == (1194,3498)
    assert (h-len(k)+2)//4 == 278 == 2*96+10*8+6
    # The whole enlarged pool can vary 107 disjoint V slices at a fixed head.
    # Even assigning both remaining legs to the partner sum gives too few sites.
    flexible_slices = (12-3)*12-1
    fixed_capacity = 2*(h-8*flexible_slices)
    assert fixed_capacity == 592 < len(c)//2

    pools = []
    for slot in range(3):
        choices = []
        masks = []
        for second_site in range(7,12):
            reverse = np.zeros((12,12,8),dtype=bool)
            reverse[[0,second_site]] = True
            reverse[1+2*slot,:10,:] = True
            masks.append(reverse)
        # Also choose whole Walsh slices independently of the enclosing U block.
        slice_sites = [(outer_site,u) for outer_site in range(12)
                       if outer_site not in (2,4,6) for u in range(12)
                       if (outer_site,u) != (0,0)]
        # Any 33 of these sites fit alongside the marker and the fixed cut.
        # Each optional slice can therefore vary at its eight physical pairs.
        assert 0 < 33 < len(slice_sites)
        variable_pairs = len(slice_sites)*len(walsh)
        allowed_pairs = h-1-(len(c)-2)//4
        assert (variable_pairs, allowed_pairs) == (856, 853)
        rng = np.random.default_rng(81+slot)
        for _ in range(3):
            reverse = np.zeros((12,12,8),dtype=bool)
            reverse[0,0,:] = True
            for j in rng.choice(len(slice_sites),33,replace=False):
                reverse[slice_sites[j]] = True
            masks.append(reverse)
        for reverse in masks:
            reverse[2+2*slot,inner[slot]*inner[3] == 1,:1] = True
            assert reverse.sum() == 278
            r = -mu[slot]*donor[anchors[slot]]*np.where(reverse.ravel(),-1,1)
            assert r[markers[slot]] == signs[slot]
            first = r.copy()
            first[markers[slot]] = 0
            re = np.concatenate([heads[:,slot],first,-r]).astype(np.int32)
            im = np.zeros_like(re)
            im[len(c)+markers[slot]] = 1
            assert np.all(re*re+im*im == 1)
            assert np.all(native_re @ re + native_im @ im == 0)
            assert np.all(native_im @ re - native_re @ im == 0)
            choices.append((re,im))
        assert len({re.tobytes() for re,_ in choices}) == len(choices)
        pools.append(choices)
    for left,right in combinations(pools,2):
        for (r,i),(s,j) in product(left,right):
            assert r @ s + i @ j == 0
            assert i @ s - r @ j == 0
    # The two real rows from one slot can choose their variants separately.
    for choices in pools:
        for (r,i),(s,j) in product(choices,repeat=2):
            first_role = np.stack([r-i,-r-i],axis=1).ravel()
            second_role = np.stack([s+j,s-j],axis=1).ravel()
            assert set(np.unique(first_role)) == set(np.unique(second_role)) == {-1,1}
            assert first_role @ second_role == 0

    # Move one undistinguished matched pair by i and one other upper row by −1.
    paired = lower[3]
    single = next(j for j in eligible if j not in lower)
    moved = [paired,h+3,single]
    unchanged = np.ones(len(c),dtype=bool)
    unchanged[moved] = False
    moved_re, moved_im = native_re[moved].copy(), native_im[moved].copy()
    moved_im[:2,-h:] = moved_re[:2,-h:]
    moved_re[:2,-h:] = 0
    moved_re[2,-h:] *= -1
    assert np.all(moved_re @ moved_re.T + moved_im @ moved_im.T == 3498*np.eye(3))
    assert np.all(moved_re @ moved_im.T == moved_im @ moved_re.T)
    assert not (native_re[unchanged] @ moved_re.T + native_im[unchanged] @ moved_im.T).any()
    assert not (native_im[unchanged] @ moved_re.T - native_re[unchanged] @ moved_im.T).any()
    for choices in pools:
        for r,i in choices:
            assert not (moved_re @ r + moved_im @ i).any()
            assert not (moved_im @ r - moved_re @ i).any()

    # Solve the phase equations on exactly the labels preserving every anchor.
    native_labels = np.r_[np.arange(h),lower]
    equations = []
    for j,label in enumerate(lower):
        different = c[:,label] != c[:,h+j]
        different[[label,h+j]] = False
        parity = np.bincount(native_labels[different],minlength=h) % 2
        equations.append(parity[eligible])
    system = np.array(equations)
    pivots, first_dependency = {}, None
    for j,column in enumerate(system.T):
        check = sum(1 << int(i) for i in np.flatnonzero(column))
        support = 1 << j
        while check and check.bit_length() in pivots:
            known, used = pivots[check.bit_length()]
            check, support = check^known, support^used
        if check:
            pivots[check.bit_length()] = check,support
        elif first_dependency is None:
            first_dependency = support
    assert len(eligible)-len(pivots) >= 438
    mask = np.array([(first_dependency >> i) & 1 for i in range(len(eligible))])
    assert mask.any() and not ((system @ mask) % 2).any()
    switched_ids = [j for j,flag in zip(eligible,mask) if flag]
    switched = np.isin(native_labels,switched_ids)
    phase_re, phase_im = native_re.copy(), native_im.copy()
    phase_im[switched,-h:] = phase_re[switched,-h:]
    phase_re[switched,-h:] = 0
    for choices in pools:
        for r,i in choices:
            assert not (phase_re @ r + phase_im @ i).any()
            assert not (phase_im @ r - phase_re @ i).any()


def test_odd_reversal_count_for_an_unmodified_head():
    k = np.array([[1,1,1,1],[1,-1,1,-1]])
    assert all(tuple(k @ np.array(word)) != (-2,0)
               for word in product([1,-1,1j,-1j],repeat=4))


def test_pair_walsh_alphabet_matches_all_256_cells():
    units = (1,-1,1j,-1j)
    off, diagonal = {}, {}
    for a,b,c,d in product(units,repeat=4):
        p,q,r,t = ((a+b+c+d)/2, (a-b+c-d)/2,
                   (a+b-c-d)/2, (a-b-c+d)/2)
        if p.imag == q.imag == r.imag == 0:
            off.setdefault((p,q,r),set()).add(t)
        if p.imag == 1 and q == r and q.imag == 0:
            diagonal.setdefault((p-1j,q),set()).add(t)
    expected = {(0,0,0): {2*z for z in units}}
    for j in range(3):
        for sign in (-2,2):
            key = [0,0,0]
            key[j] = sign
            expected[tuple(key)] = {0}
    for p,q,r in product((-1,1),repeat=3):
        expected[p,q,r] = {-p*q*r}
    assert off == expected
    assert diagonal == {(1,0):{1-1j,-1+1j}, (-1,0):{-1-1j,1+1j},
                        (0,1):{-1j}, (0,-1):{-1j}}
