"""Exact Paley actions and a physical rational square with both quaternion symmetries."""

import numpy as np


def eye(size):
    return np.eye(size, dtype=np.int64)


def walsh(size):
    return np.array([[(-1) ** (i & j).bit_count() for j in range(size)]
                     for i in range(size)], dtype=np.int64)


def right(a, b, c, d):
    return np.array([[a, b, c, d], [-b, a, -d, c],
                     [-c, d, a, -b], [-d, -c, b, a]], dtype=np.int64)


def paley_actions(prime):
    infinity = prime
    squares = {x * x % prime for x in range(1, prime)}
    conference = np.zeros((prime + 1, prime + 1), dtype=np.int64)
    reflection, inversion = np.zeros_like(conference), np.zeros_like(conference)
    conference[infinity, :prime], conference[:prime, infinity] = 1, -1
    reflection[infinity, infinity] = -1
    inversion[0, infinity], inversion[infinity, 0] = -1, 1
    for x in range(prime):
        reflection[-x % prime, x] = 1
        if x:
            inversion[-pow(x, -1, prime) % prime, x] = 1 if x in squares else -1
        for y in range(prime):
            if x != y:
                conference[x, y] = 1 if (y - x) % prime in squares else -1
    assert np.array_equal(inversion @ conference, conference @ inversion)
    assert np.array_equal(inversion @ reflection, -reflection @ inversion)
    assert np.array_equal(inversion @ inversion, -eye(prime + 1))
    return conference, reflection, inversion


def conference_orbits():
    cp, rp, up = paley_actions(3)
    cr, rr, ur = paley_actions(7)
    hr = (eye(8) + cr) @ rr
    conference = np.kron(cp, hr) + np.kron(eye(4), cr)
    m = len(conference)
    j1, j2 = np.kron(up, eye(8)), np.kron(rp, ur)
    assert np.array_equal(j1 @ j2, -j2 @ j1)
    for action in (j1, j2):
        assert np.array_equal(action.T, -action)
        assert np.array_equal(action @ conference, conference @ action)

    orbit_bases, used = [], set()
    for i in range(m):
        if i not in used:
            v = eye(m)[:, i]
            orbit = np.column_stack((v, j1 @ v, j2 @ v, j1 @ j2 @ v))
            labels = set(np.flatnonzero(np.any(orbit, axis=1)).tolist())
            assert len(labels) == 4 and not used.intersection(labels)
            used.update(labels)
            orbit_bases.append(orbit)
    assert len(used) == m
    return conference, j1, j2, orbit_bases


def test_equivariant_native_and_exact_rational_completion():
    conference, j1, j2, orbit_bases = conference_orbits()
    m, k, t, g, ell, n = 32, 2, 3, 64, 60, 252
    assert g == m * k and n == g * t + ell
    # Each group of four adjacent quaternion coordinates maps to one
    # physical conference orbit at a common dyadic index.
    basis = np.column_stack([np.kron(orbit, eye(k)[:, [a]])
                             for orbit in orbit_bases for a in range(k)])
    assert np.array_equal(basis.T @ basis, eye(g))
    orbit_signs = sum(((-1) ** index) * abs(orbit).sum(axis=1)
                      for index, orbit in enumerate(orbit_bases))
    assert set(orbit_signs) == {-1, 1}
    first = np.kron(conference, walsh(k)) + eye(g)
    holes = np.kron(np.diag(orbit_signs), np.array([[0, 1], [-1, 0]]))
    # The literal small two-weight seed has P=I_2, Q=0 and H=H_2.
    native = (np.kron(first, walsh(4)[1:, 1:])
              + np.kron(holes, np.ones((t, t), dtype=np.int64)))
    assert set(np.unique(native)) == {-1, 1}
    old_constant = -first + t * holes
    assert np.array_equal(old_constant + old_constant.T, -2 * eye(g))

    # In orbit coordinates take 15 of 16 whole quaternion columns.
    # This control tests the symmetry and Gram, not lattice saturation.
    donor = np.kron(walsh(16), right(1, 1, 1, 1))
    w, deleted = donor[:, :ell], donor[:, ell:]
    d = np.kron(eye(ell // 4), right(0, 7, 3, 1))  # norm 59
    on_kernel = right(0, 15, 5, 1)  # norm 251
    numerator = w @ d @ w.T + deleted @ on_kernel @ deleted.T
    wing = basis @ w
    # numerator/g acts as transferred D on im(w), and as on_kernel
    # on its complement; the next assertions are all integer identities.
    s_num = basis @ numerator @ basis.T
    assert np.array_equal(s_num.T, -s_num)
    assert np.array_equal(s_num @ wing, g * wing @ d)
    assert np.array_equal(s_num @ s_num, g*g*(t*wing @ wing.T - (n-1)*eye(g)))
    assert np.array_equal(d @ d, t*wing.T @ wing - (n-1)*eye(ell))
    denominator = g * t
    leading = (denominator * native
               + np.kron(s_num - g * (eye(g) + old_constant),
                         np.ones((t, t), dtype=np.int64)))
    physical_wing = np.repeat(wing, t, axis=0)
    square = np.block([[leading, denominator * physical_wing],
                       [-denominator * physical_wing.T, -denominator * (eye(ell) + d)]])
    assert np.any(leading % denominator != 0)
    assert np.array_equal(square @ square.T, denominator**2 * n * eye(n))
    assert np.array_equal(square.T @ square, denominator**2 * n * eye(n))

    for action in (j1, j2):
        on_native = np.kron(action, eye(k))
        standard = basis.T @ on_native @ basis
        unit = standard[:4, :4]
        assert np.array_equal(standard, np.kron(eye(g // 4), unit))
        physical_action = np.kron(on_native, eye(t))
        assert np.array_equal(physical_action @ native, native @ physical_action)
        border_action = np.kron(eye(ell // 4), unit)
        assert np.array_equal(on_native @ wing, wing @ border_action)
        full_action = np.zeros((n, n), dtype=np.int64)
        full_action[:g*t, :g*t], full_action[g*t:, g*t:] = physical_action, border_action
        assert np.array_equal(full_action @ square, square @ full_action)


def test_same_orbit_flips_meet_the_integral_gram_congruence():
    conference, j1, j2, orbits = conference_orbits()
    m, k, t = 32, 4, 3
    g = m*k
    n = (t+1)*((m-1)*k+1)
    ell = n - t*g
    assert (n, ell) == (500, 116)
    basis = np.column_stack([np.kron(orbit, eye(k)[:, [i]])
                             for orbit in orbits for i in range(k)])
    # Two odd words per site and two even words. Their four physical
    # components have equal minus parity, also after the signed gauge.
    donor = np.kron(walsh(g//4)[:, :ell//4], right(1, 1, 1, 1))
    for qrow in range(g//4):
        if qrow % k in (0, 1):
            donor[4*qrow:4*qrow+4, :4] = right(-1, 1, 1, 1)
    wing = basis @ donor
    counts = (wing < 0).sum(axis=1)
    assert np.all(counts.reshape(m, k).sum(axis=1) % 2 == 0)
    assert set(counts % 2) == {0, 1}

    signs = np.triu(np.ones((k, k), dtype=np.int64), 1)
    local = np.repeat((signs-signs.T)[None, :, :], m, axis=0)
    cross = -np.kron(conference, walsh(k))
    native = cross.copy()
    for site in range(m):
        block = slice(site*k, (site+1)*k)
        native[block, block] = t*local[site]
    difference = (native.sum(axis=1) - 1 - 2*counts) % 4
    assert np.any(difference)
    flips = 0
    for orbit in orbits:
        rep = int(np.flatnonzero(orbit[:, 0])[0])
        bad = np.flatnonzero(difference[rep*k:(rep+1)*k])
        assert len(bad) % 2 == 0
        sites = np.flatnonzero(np.any(orbit, axis=1))
        for a, b in zip(bad[::2], bad[1::2]):
            flips += 1
            local[sites, a, b] *= -1
            local[sites, b, a] *= -1
    assert flips
    for site in range(m):
        block = slice(site*k, (site+1)*k)
        native[block, block] = t*local[site]
    for j in (j1, j2):
        action = np.kron(j, eye(k))
        assert np.array_equal(action @ native, native @ action)
    defect = (n-1)*eye(g) + native @ native - t*wing @ wing.T
    assert np.all(defect % (4*t) == 0)
    assert not np.any(np.diag(defect))
    assert np.any(defect)

    # Check parity after assembling the physical matrix, including the
    # effect of transposing the symmetric tile on each diagonal fibre.
    tile = walsh(t + 1)[1:, 1:]
    native_signs = (np.kron(eye(g) - cross, tile)
                    + np.kron((native - cross) // t, np.ones_like(tile)))
    border = np.repeat(wing, t, axis=0)
    pair_block = np.array([[1, 1], [-1, 1]], dtype=np.int64)
    rotate = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    upper = np.triu(np.ones((ell // 2, ell // 2), dtype=np.int64), 1)
    corner_upper = np.kron(upper, pair_block)
    corner = corner_upper - corner_upper.T + np.kron(eye(ell // 2), rotate - eye(2))
    rows = np.column_stack((native_signs, border))
    top_parity = np.count_nonzero(rows[0] < 0) % 2
    bottom = np.column_stack((-border.T, corner))
    to_reverse = (np.count_nonzero(bottom < 0, axis=1) % 2 != top_parity)
    assert np.array_equal(to_reverse[::2], to_reverse[1::2])
    for pair in np.flatnonzero(to_reverse[::2]):
        a = 2 * pair
        corner[a, a + 1] *= -1
        corner[a + 1, a] *= -1
    physical = np.block([[native_signs, border], [-border.T, corner]])
    assert set(np.unique(physical)) == {-1, 1}
    partner = np.argmax(np.abs(np.kron(j1, eye(k))), axis=0)
    for vectors in (physical, physical.T):
        dots = vectors @ vectors.T
        assert np.array_equal(np.diag(dots), np.full(n, n))
        assert np.all(dots % 4 == 0)
        top_blocks = dots[:t*g, :t*g].reshape(g, t, g, t)
        assert not np.any(top_blocks[np.arange(g), :, partner, :])
        assert np.all(top_blocks[np.arange(g), :, np.arange(g), :] == n * eye(t))
        pair_dots = dots[t*g:, t*g:][::2, 1::2].diagonal()
        assert np.all(pair_dots == 0)


def test_marked_gaussian_rows_give_full_lattice_and_even_site_parities():
    from flint import fmpz_mat

    real = walsh(8)[:, :4]
    imag = real.copy()
    marked = [1, 2, 4, 5]
    for i, j in zip(marked, range(4)):
        imag[i, j] *= -1
    resets = np.array([[1, 1, 1, 1], [1, 1, 1, 1],
                       [1, -1, -1, -1], [-1, -1, -1, -1],
                       [-1, -1, -1, -1], [1, -1, -1, 1],
                       [1, -1, -1, 1], [-1, -1, -1, 1]], dtype=np.int64)
    real = real * resets
    imag *= resets
    bank = np.empty((16, 8), dtype=np.int64)
    bank[::2, ::2], bank[::2, 1::2] = real, imag
    bank[1::2, ::2], bank[1::2, 1::2] = -imag, real
    block_parity = ((real[1:] - real[0] + imag[1:] - imag[0]) // 2) % 2
    expected = np.zeros((7, 4), dtype=np.int64)
    for i, j in zip(marked, range(4)):
        expected[i-1, j] = 1
    assert np.array_equal(block_parity, expected)
    weights = (bank < 0).sum(axis=1).reshape(2, 4, 2)
    assert np.all(weights.sum(axis=1) % 2 == 0)
    # Differences of corresponding Gaussian components suffice, before
    # adjoining the reference word or taking arbitrary pair differences.
    differences = (bank[2:] - np.tile(bank[:2], (7, 1))) // 2
    smith = fmpz_mat(differences.tolist()).snf()
    assert [smith[j, j] for j in range(8)] == [1] * 8
