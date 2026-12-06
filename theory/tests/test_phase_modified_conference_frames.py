from itertools import product

import numpy as np

from theory.tests.test_mixed_conference_completion import fixture


def all_eligible(c, donor_re, donor_im, tail, tr, ti):
    """Recover an unrestricted head from every literal tail, then quotient row phases."""
    a = len(c)
    ur = tr @ donor_re.T + ti @ donor_im.T
    ui = ti @ donor_re.T - tr @ donor_im.T
    # -(ur+i*ui)(C+iI)/a is the only possible complex head.
    hr, hi = ui-ur @ c, -ur-ui @ c
    valid = np.all(((np.abs(hr) == a) & (hi == 0)) | ((np.abs(hi) == a) & (hr == 0)),axis=1)
    hr, hi = hr[valid], hi[valid]
    head = np.where(hr == a, 0, np.where(hi == a, 1, np.where(hr == -a, 2, 3)))
    words = np.concatenate([head,tail[valid]],axis=1)
    return np.unique((words-words[:,:1]) % 4,axis=0)


def find_clique(edges, needed):
    def extend(chosen, available):
        if len(chosen) == needed:
            return chosen
        while len(chosen) + len(available) >= needed:
            j, *later = available
            answer = extend(chosen+[j], [i for i in later if edges[i,j]])
            if answer is not None:
                return answer
            available = later
        return None
    return extend([],list(range(len(edges))))


def test_all_16_label_masks_at_width_fourteen():
    _, c, b, _ = fixture()
    labels = [0,1,2,3,3,2]
    pairs = [(3,4),(2,5)]
    re = np.array([1,0,-1,0],dtype=np.int32)
    im = np.array([0,1,0,-1],dtype=np.int32)
    tail = np.array(list(product(range(4),repeat=8)),dtype=np.int16)
    tr, ti = re[tail], im[tail]
    completed = []
    for mask in product((0,1), repeat=4):
        bits = np.array(mask)[labels]
        phase = np.zeros_like(b)
        phase[:,4:] = bits[:,None]
        br, bi = b*re[phase], b*im[phase]
        rows = all_eligible(c,br,bi,tail,tr,ti)
        types = (rows[:,-4:] % 2).sum(axis=1) % 2
        shifted = (rows[:,:6] + types[:,None]*(bits[0]-bits[None,:])) % 4
        assert np.all(shifted % 2 == 0)
        signed = re[shifted]
        parities = []
        for r,s in pairs:
            others = [j for j in range(6) if j not in (r,s)]
            different = c[others,r] != c[others,s]
            parity = sum(different & (bits[others] != bits[r])) % 2
            assert parity == sum(different*bits[others]) % 2
            parities.append(parity)
            assert np.all(signed[:,r]*signed[:,s] == 1-2*(types*(1+parity) % 2))

        wr, wi = re[rows], im[rows]
        edges = (wr @ wr.T + wi @ wi.T == 0) & (wi @ wr.T == wr @ wi.T)
        chosen = find_clique(edges,8)
        assert (chosen is None) == any(parities)
        if chosen is None:
            continue
        completed.append(mask)
        chosen = np.array(chosen)
        assert np.bincount(types[chosen],minlength=2).tolist() == [4,4]
        if len(set(mask)) == 2:
            assert len(rows) == 8
        nr = np.hstack([c,br])
        ni = np.hstack([np.eye(6,dtype=int),bi])
        square_re, square_im = np.vstack([nr,wr[chosen]]), np.vstack([ni,wi[chosen]])
        assert np.array_equal(square_re @ square_re.T + square_im @ square_im.T,
                              14*np.eye(14,dtype=int))
        assert np.array_equal(square_re @ square_im.T, square_im @ square_re.T)
        for t in (0,1):
            x = signed[chosen[types[chosen] == t],:4]
            gram = x.T @ x
            assert np.array_equal(gram[:,[3,2]],(4*np.eye(4,dtype=int))[:,[3,2]])
            assert np.all(gram[bits[:4,None] != bits[None,:4]] == 0)
            if t == 0:
                y = im[rows[chosen[types[chosen] == 0],6:10]]
                doubled = x[:,[3,2]]
                assert np.array_equal(y @ b[4:,:4].T, doubled)
                assert np.array_equal(y.T @ doubled, b[4:,:4].T)
    assert completed == [(0,0,0,0),(0,1,0,1),(1,0,1,0),(1,1,1,1)]
