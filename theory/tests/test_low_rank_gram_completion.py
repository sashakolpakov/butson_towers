"""Literal tensor, sign-fill and principal-crop checks for the Gram rank bound."""

from itertools import product

import numpy as np
import pytest
from flint import fmpz_mat, fmpz_poly


def walsh(order):
    return np.array([[(-1) ** ((row & col).bit_count()) for col in range(order)]
                     for row in range(order)], dtype=np.int64)


def rank(matrix):
    return fmpz_mat(matrix.tolist()).rank()


def test_three_commuting_auxiliaries_in_a_literal_symmetric_design():
    # The seven signed translations anticommute and square to -I.
    units = []
    for shift, phase in enumerate([0, 1, 3, 6, 7, 4, 5, 2]):
        unit = np.zeros((8, 8), dtype=np.int64)
        for row in range(8):
            unit[row, row ^ shift] = (-1) ** ((row & phase).bit_count())
        units.append(unit)
    twist = units[1] @ units[2] @ units[4]
    outer = [(units[3] + units[5]) @ twist, twist, (units[6] + units[7]) @ twist]
    for i, matrix in enumerate(outer):
        assert np.array_equal(matrix, matrix.T)
        assert np.array_equal(matrix @ matrix, [2, 1, 2][i] * np.eye(8))
        for other in outer[:i]:
            assert not np.any(matrix * other)
            assert np.all(matrix @ other + other @ matrix == 0)

    h, b, c = 2, 4, 2
    aux = [np.kron(np.kron(walsh(h), walsh(b)), walsh(c)),
           np.kron(np.kron(np.eye(h, dtype=np.int64), walsh(b)), np.eye(c, dtype=np.int64)),
           np.kron(np.kron(walsh(h), np.eye(b, dtype=np.int64)), np.eye(c, dtype=np.int64))]
    assert [rank(np.abs(factor)) for factor in aux] == [1, h*c, b*c]
    weighing = sum(np.kron(matrix, factor) for matrix, factor in zip(outer, aux))
    weight = 2*h*b*c + b + 2*h
    assert weight == 40
    assert np.array_equal(weighing @ weighing, weight * np.eye(len(weighing)))
    mask = np.ones_like(weighing) - sum(np.kron(np.abs(matrix), np.abs(factor))
                                        for matrix, factor in zip(outer, aux))
    assert np.array_equal(mask, weighing == 0)
    assert rank(mask) == 52 <= 1 + 8*(1 + h*c + b*c)
    signs = weighing + mask
    assert np.all(np.abs(signs) == 1)
    assert np.array_equal(signs, signs.T)


@pytest.mark.parametrize("removed, actual_rank", [([0, 1, 2, 3], 12), ([1, 8, 13, 23], 14)])
def test_nonzero_cropped_gram_defect_and_exact_surviving_singular_values(removed, actual_rank):
    # A symmetric conference of order six makes the rank estimate nonvacuous
    # already at n=20. The second crop crosses four different tensor fibres.
    conference = np.ones((6, 6), dtype=np.int64)
    for row in range(5):
        for col in range(5):
            conference[row+1, col+1] = [0, 1, -1, -1, 1][(row-col) % 5]
    conference[0, 0] = 0
    weighing = np.kron(conference, walsh(4))
    n = 20
    assert np.array_equal(weighing @ weighing, n * np.eye(24))
    keep = np.array(sorted(set(range(24)) - set(removed)))
    fill = (weighing == 0).astype(np.int64)
    selected = np.ix_(keep, keep)
    cropped = weighing[selected]
    cross = weighing[np.ix_(keep, removed)]
    assert np.array_equal(cropped @ cropped + cross @ cross.T, n * np.eye(n))
    signs = (weighing + fill)[selected]
    assert np.array_equal(signs, signs.T) and np.all(np.abs(signs) == 1)
    defect = signs @ signs - n*np.eye(n, dtype=np.int64)
    assert rank(defect) == actual_rank
    assert actual_rank <= len(removed) + 2*rank(fill) < n


@pytest.mark.parametrize("h,b", [(12, 20), (52, 24), (252, 32), (12, 16)])
def test_two_auxiliary_weights_cover_the_whole_period(h, b):
    # Enumerate independent coefficient triples; do not invert h/4
    # or manufacture their residues using the constructive proof.
    from math import gcd

    s = h // 4
    assert h == 4*s and s % 2 == 1 and gcd(s, b) == 1
    a = h*b
    position = 1 << (2*b-1).bit_length()
    period = a*position//4
    residues = set()
    for z, u, v in product(range(0, position//4, 2), range(2*b), range(s)):
        assert u & (position * v) == 0
        residues.add((a*z + h*u + b*position*v) % period)
    assert residues == set(range(0, period, 4))

    # The odd-unit low bank uses one of each dyadic bit. Check the
    # independent even high bank by enumerating actual subset sums.
    reserve = 1 << (max(position, position*s)-1).bit_length()
    r = 4*reserve
    high_sums = {0}
    for j in range(1, (r//4).bit_length()):
        bit = 1 << j
        for _ in range(1 if bit < reserve else 2):
            high_sums |= {value+bit for value in high_sums}
    assert high_sums == set(range(0, r-reserve-1, 2))


def test_amicable_dense_and_skew_paley_channels():
    # Prime 3 gives a skew conference with an explicit signed reverser.
    conference = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                           [-1, -1, 0, 1], [-1, 1, -1, 0]], dtype=np.int64)
    reverser = np.eye(4, dtype=np.int64)[[0, 1, 3, 2]]
    reverser[0] *= -1
    assert np.array_equal(reverser @ conference @ reverser, -conference)
    # Rowwise fills preserve the full determinant in expectation.
    determinants = [fmpz_mat((conference + np.diag(signs)).tolist()).det()
                    for signs in product([-1, 1], repeat=4)]
    assert sum(determinants) == 16*fmpz_mat(conference.tolist()).det() != 0
    full = (np.eye(4, dtype=np.int64) + conference) @ reverser
    assert np.array_equal(full, full.T)
    assert np.array_equal(full @ full, 4*np.eye(4))
    channels = [np.kron(full, walsh(4)), np.kron(full, np.eye(4, dtype=np.int64)),
                np.kron(conference, walsh(4))]
    assert [rank(np.abs(channel)) for channel in channels] == [1, 4, 4]
    assert [int((channel @ channel.T)[0, 0]) for channel in channels] == [16, 4, 12]
    for j, channel in enumerate(channels):
        for other in channels[:j]:
            assert np.array_equal(channel @ other.T, other @ channel.T)
            assert np.array_equal(channel.T @ other, other.T @ channel)

    # Independent symmetric disjoint Clifford coefficients of order four.
    identity = np.eye(2, dtype=np.int64)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    outer = [np.kron(x, identity), np.kron(z, x), np.kron(z, z)]
    entire = sum(np.kron(matrix, channel) for matrix, channel in zip(outer, channels))
    assert np.all(np.abs(entire) <= 1)
    assert not np.array_equal(entire, entire.T)
    for gram in (entire @ entire.T, entire.T @ entire):
        assert np.array_equal(gram, 32*np.eye(len(entire)))


@pytest.mark.parametrize("h,b", [(4, 12), (28, 20), (244, 24)])
def test_dense_channel_allocation_preserves_high_weights(h, b):
    a = h*b
    position = 1 << (2*b-1).bit_length()
    r = 1 << (32*a).bit_length()
    weight_full = (r-3)*a
    for deficit in range(4*a*b, 4*a*b + a*position, 4):
        n = weight_full-deficit
        # Brute force the two low counts via their short required ranges.
        # The divisibility filter makes the third count a multiple of position.
        u = next(u for u in range(2*b) if (deficit-(a-h)*u) % (8*b) == 0)
        residual = (deficit-(a-h)*u)//b
        w = next(w for w in range(0, position//4, 2) if (residual-h*w) % position == 0)
        x = residual-h*w
        assert 0 <= x < r//4 and x % position == 0
        assert (x & u) == (x & w) == 0 and w % 2 == 0
        z = r-3-u-w-x
        assert n == a*z + h*u + (a-b)*x


@pytest.mark.parametrize("rows,cols,successes", [
    ([0, 1, 2, 3], [0, 1, 2, 4], 2),
    ([0, 1, 2, 3], [0, 1, 4, 5], 0),
    ([0, 1, 4, 5], [0, 2, 4, 6], 4),
])
def test_exact_row_fill_clauses_match_exhaustive_assignments(rows, cols, successes):
    conference = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                           [-1, -1, 0, 1], [-1, 1, -1, 0]])
    reverser = np.eye(4, dtype=np.int64)[[0, 1, 3, 2]]
    reverser[0] *= -1
    paley = (np.eye(4, dtype=np.int64) + conference) @ reverser
    weighing = np.kron(np.eye(2, dtype=np.int64), paley)
    crop = weighing[np.ix_(rows, cols)]
    n = len(rows)
    words = [(np.where(row == 0, -1, row), np.where(row == 0, 1, row))
             for row in crop]
    reach = np.eye(2*n, dtype=bool)
    for i in range(n):
        for j in range(i):
            for a, b in product(range(2), repeat=2):
                if words[i][a] @ words[j][b] != 0:
                    reach[2*i+a, 2*j+1-b] = True
                    reach[2*j+b, 2*i+1-a] = True
    for pivot in range(2*n):
        reach |= reach[:, [pivot]] & reach[[pivot], :]
    satisfiable = all(not (reach[2*i, 2*i+1] and reach[2*i+1, 2*i]) for i in range(n))

    count = 0
    for signs in product([-1, 1], repeat=n):
        resulting = crop + np.asarray(signs)[:, None]*(crop == 0)
        if np.array_equal(resulting @ resulting.T, n*np.eye(n)):
            count += 1
    assert count == successes
    assert satisfiable == (count > 0)


def test_row_sign_bias_rules_out_every_order_96_crop():
    conference = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                           [-1, -1, 0, 1], [-1, 1, -1, 0]])
    weighing = np.kron(conference, walsh(32))
    n, d = 96, 32
    assert np.array_equal(weighing @ weighing.T, n*np.eye(n+d))
    assert np.all((weighing == 0).sum(axis=1) == d)
    assert np.all((weighing == 0).sum(axis=0) == d)
    # The universal lower bound already violates the necessary inequality.
    assert (d*(n-d))**2 > 4*n**3
    # Deleting two different complete blocks attains the total-hole bound.
    selected_rows = list(range(d, n+d))
    selected_cols = list(range(d)) + list(range(2*d, n+d))
    retained = weighing[np.ix_(selected_rows, selected_cols)]
    holes = (retained == 0).sum(axis=1)
    assert holes.sum() == d*(n-d)
    assert int(holes @ holes) > 4*n*n
    sums = weighing[:, selected_cols].sum(axis=1)
    assert int(sums @ sums) == n*n


def test_three_structured_fills_cover_the_holes_at_low_rank():
    h, b = 4, 8
    skew = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                     [-1, -1, 0, 1], [-1, 1, -1, 0]])
    reversal = np.eye(h, dtype=np.int64)[[0, 1, 3, 2]]
    reversal[0] *= -1
    full = (np.eye(h, dtype=np.int64) + skew) @ reversal
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    identity = np.eye(2, dtype=np.int64)
    high, sparse, dense, empty = (np.kron(x, identity), np.kron(z, x),
                                  np.kron(z, z), np.kron(x, x))
    hb = walsh(b)
    weighing = (np.kron(high, np.kron(full, hb))
                + np.kron(sparse, np.kron(full, np.eye(b, dtype=np.int64)))
                + np.kron(dense, np.kron(skew, hb)))
    n = h*b + h + (h-1)*b
    assert np.array_equal(weighing @ weighing.T, n*np.eye(len(weighing)))

    grouped = np.kron(walsh(2), np.ones((b//2, b//2), dtype=np.int64))
    all_h = np.ones((h, h), dtype=np.int64)
    fill = (np.kron(empty, np.kron(all_h, hb))
            + np.kron(sparse, np.kron(all_h, hb-np.diag(np.diag(hb))))
            + np.kron(dense, np.kron(np.eye(h, dtype=np.int64), grouped)))
    assert np.array_equal(np.abs(fill), weighing == 0)
    assert np.all(np.abs(weighing+fill) == 1)
    assert rank(fill) == 56 <= 3*len(high)*b
    # Positive coefficients after the shift exclude Gram roots at or above 22².
    characteristic = fmpz_mat((fill.T @ fill).tolist()).charpoly()
    assert all(c > 0 for c in characteristic(fmpz_poly([22**2, 1])).coeffs())


def test_symmetric_fibre_sign_fill_and_crop_anticommutator():
    units = []
    for shift, phase in enumerate((0, 1, 3, 6, 7, 4, 5, 2)):
        unit = np.zeros((8, 8), dtype=np.int64)
        for i in range(8):
            unit[i, i ^ shift] = (-1) ** (i & phase).bit_count()
        units.append(unit)
    twist = units[1] @ units[2] @ units[4]
    dense, low_h, low_b = (units[i] @ twist for i in (3, 5, 6))
    unused = twist + units[7] @ twist
    extra = sum(np.abs(units[i] @ twist) for i in (1, 2, 4))
    assert not np.any(extra - extra.T)

    # The two class indicators are both 2-eigenvectors of this Bush matrix.
    j = np.ones((2, 2), dtype=np.int64)
    cross = np.array([[1, -1], [-1, 1]])
    hh = np.block([[j, cross], [cross, j]])
    hb = walsh(4)
    ih = np.eye(4, dtype=np.int64)
    donor = (np.kron(dense, np.kron(hh, hb))
             + np.kron(low_h, np.kron(hh, ih))
             + np.kron(low_b, np.kron(ih, hb)))
    assert np.array_equal(donor @ donor, 24*np.eye(128))
    dh = np.kron(walsh(2), j)
    db = dh.copy()
    assert rank(dh) == 2
    assert np.array_equal(hh @ dh, dh @ hh)
    commuting_fill = np.kron(unused, np.kron(dh, hb))
    fill = (commuting_fill + np.kron(extra, np.kron(dh, hb))
            + np.kron(low_h, np.kron(dh, hb - np.diag(np.diag(hb))))
            + np.kron(low_b, np.kron(hh - np.diag(np.diag(hh)), db)))
    assert np.array_equal(np.abs(fill), donor == 0)
    assert np.array_equal(fill, fill.T)
    assert np.all(np.abs(donor + fill) == 1)
    assert not np.any(donor @ commuting_fill + commuting_fill @ donor)

    keep = np.arange(0, 128, 3)[:24]
    lost = np.setdiff1d(np.arange(128), keep)
    a = donor[np.ix_(keep, keep)]
    f = commuting_fill[np.ix_(keep, keep)]
    b = donor[np.ix_(keep, lost)]
    v = commuting_fill[np.ix_(keep, lost)]
    assert np.array_equal(a @ f + f @ a, -(b @ v.T + v @ b.T))
    assert np.array_equal(a @ a + b @ b.T, 24*np.eye(24))


def test_symmetric_fill_energy_average_uses_only_paired_indices():
    # Check the exact average, including both diagonal entries and holes.
    donor = np.array([[1, 0, -1, 0], [0, -1, 0, 1],
                      [-1, 0, 0, 0], [0, 1, 0, 0]])
    fill = (donor == 0).astype(np.int64)
    n = len(donor)
    p = n*np.eye(n, dtype=np.int64) - donor @ donor
    mixed_traces = []
    energies = []
    even_terms = []
    for signs in product((-1, 1), repeat=n):
        k = fill * np.outer(signs, signs)
        mixed_traces.append(np.trace(donor @ k @ donor @ k))
        even_terms.append(np.sum((k @ k - p)**2)
                          + 2*np.trace(donor @ donor @ k @ k))
        for eta in (-1, 1):
            value = donor + eta*k
            energies.append(np.sum((value @ value - n*np.eye(n, dtype=np.int64))**2))
    pairing_one = np.sum(np.outer(np.diag(donor), np.diag(donor))*fill**2)
    pairing_two = np.sum(np.outer(np.diag(fill), np.diag(fill))*donor**2)
    assert sum(mixed_traces) == len(mixed_traces)*(pairing_one + pairing_two)
    assert sum(energies) == 2*sum(even_terms) + 4*sum(mixed_traces)
