"""Exact traces, binary ranks, and clique enumeration on physical donor panels."""

from itertools import product

import pytest
from sympy import I, Matrix, Poly, Symbol, eye

from theory.code.quaternary_four_bank_profiles import (
    find_tight_four_bank_panels, screen_quaternary_four_banks,
)


UNITS = (1, I, -1, -I)
ORDER_TEN = '''0000000000 0002231123 0020123220 0021302312 0113223002
               0202033211 0211021333 0230102132 0233211310 0322310131'''.split()
ORDER_FOURTEEN = '''00212300000000 01230233331111 02013203210022 02132013130231
                    00002020322021 03121112002012 00000322010202 00321100223202
                    01233002312333 02312322232103 01020220102330 02211121310220
                    03103201122210 03330031130023'''.split()


def four_word(n):
    return (0, n // 16, n // 4 % 4, n % 4)


def order_six_banks():
    return [list(map(four_word, ids)) for ids in ((10, 40), (), (4, 18), (33, 63))]


def scalar_matrix(rows):
    return Matrix([[UNITS[int(e)] for e in row] for row in rows])


def column_gram(banks):
    stack = scalar_matrix([row for bank in banks for row in bank])
    return stack.H * stack


def test_spectra_and_exact_energies_on_four_known_widths():
    banks4 = order_six_banks()
    split = [banks4[0], [banks4[2][0]], [banks4[2][1]], banks4[3]]
    banks6 = [[ORDER_TEN[i][-6:] for i in group]
              for group in ((0, 5), (1, 2, 6, 8), (7, 9), (3, 4))]
    banks8 = [[ORDER_FOURTEEN[i][-8:] for i in group]
              for group in (range(4), range(4, 6), range(6, 10), range(10, 14))]
    x = Symbol('x')
    for banks in ([['00'], ['02'], [], []], banks4, split, banks6, banks8):
        report = screen_quaternary_four_banks(banks)
        w = report.width
        assert report.certifies_tight_panel
        assert column_gram(banks) == (2 * w - 2) * eye(w)
        for pair in report.pairs:
            i, j = pair.bank_indices
            gram = column_gram([banks[i], banks[j]]) if banks[i] or banks[j] else 0 * eye(w)
            k = pair.odd_grid_copies
            polynomial = 1
            for even in range(0, 2*w, 4):
                polynomial *= (x-even)**(2-k) * (x-even-2)**k
            actual = gram.charpoly(x).all_coeffs()
            assert actual == Poly(polynomial, x).all_coeffs()
            reported_polynomial = Poly(1, x)
            for eigenvalue in pair.predicted_eigenvalues:
                reported_polynomial *= Poly(x-eigenvalue, x)
            assert reported_polynomial.all_coeffs() == actual
            assert (gram*gram).trace().expand() == (len(banks[i]) + len(banks[j]))*w*w + 2*pair.cross_energy
            assert pair.dephased_mask_rank == (w - 2 if k == 2 else None)


def test_energies_and_binary_ranks_survive_common_coordinate_and_row_gauges():
    banks = order_six_banks()
    shuffled = [[tuple((r + j + row[3-j]) % 4 for j in range(4))
                 for r, row in enumerate(reversed(bank), i)] for i, bank in enumerate(banks)]
    assert screen_quaternary_four_banks(banks) == screen_quaternary_four_banks(shuffled)


def test_saturated_and_impossible_heights_report_the_specific_failure():
    real = ['0000', '0022', '0202', '0220']
    bad = [real[:2], real[2:], real[:1], real[1:2]]
    report = screen_quaternary_four_banks(bad)
    pair = report.pairs[0]
    assert (pair.odd_grid_copies, pair.cross_energy, pair.required_cross_energy) == (2, 0, 8)
    assert (pair.dephased_mask_rank, pair.required_mask_rank) == (0, 2)
    assert not report.certifies_tight_panel
    assert column_gram(bad) != 6 * eye(4)
    outside = screen_quaternary_four_banks([real, real[:2], [], []])
    assert outside.pairs[0].odd_grid_copies == 4
    assert outside.pairs[0].required_cross_energy is None
    assert outside.pairs[0].predicted_eigenvalues is None
    assert not outside.certifies_tight_panel


def test_tight_panel_from_four_full_donors_can_have_no_flat_complement_column():
    donors = [line.split() for line in (
        '001220 202010 000001 013313 022100 032022',
        '120220 210202 222100 020001 001200 022232',
        '022133 330030 000223 013010 020302 032321',
        '022311 332232 000221 012123 020102 031030',
    )]
    for donor in donors:
        assert column_gram([donor]) == 6*eye(6)
    banks = [donor[:h] for donor, h in zip(donors, (2, 4, 2, 2))]
    assert screen_quaternary_four_banks(banks).certifies_tight_panel
    assert column_gram(banks) == 10*eye(6)

    # A putative new column has ten phases. Its two five-entry halves must
    # have opposite scores against all six panel columns. Negation preserves
    # the unrestricted second half, so simply compare the two score sets.
    roots = ((1, 0), (0, 1), (-1, 0), (0, -1))
    rows = [tuple(map(int, row)) for bank in banks for row in bank]

    def scores(half, phases):
        result = set()
        for word in phases:
            score = [0]*12
            for row, e in zip(half, word):
                for j, r in enumerate(row):
                    real, imag = roots[(e-r) % 4]
                    score[2*j] += real
                    score[2*j+1] += imag
            result.add(tuple(score))
        return result

    left = scores(rows[:5], ((0,) + u for u in product(range(4), repeat=4)))
    right = scores(rows[5:], product(range(4), repeat=5))
    assert left.isdisjoint(right)


def test_cliques_agree_with_direct_gram_on_all_candidate_tuples():
    first, empty, third, fourth = order_six_banks()
    libraries = [[first, third, first[:1]], [empty, third[:1]],
                 [third, third[1:], first], [fourth, third, fourth[:1]]]
    expected = set()
    for chosen in product(*(range(len(lib)) for lib in libraries)):
        banks = [lib[k] for lib, k in zip(libraries, chosen)]
        if sum(map(len, banks)) == 6 and column_gram(banks) == 6*eye(4):
            expected.add(chosen)
    assert (0, 0, 0, 0) in expected and (0, 1, 1, 0) in expected
    assert len(expected) < 54
    matches = list(find_tight_four_bank_panels(iter(map(iter, libraries))))
    assert [m.library_indices for m in matches] == sorted(expected)
    for match in matches:
        assert match.profile.certifies_tight_panel
        assert match.profile == screen_quaternary_four_banks(match.banks)
        assert match.banks == tuple(tuple(library[k]) for library, k in zip(libraries, match.library_indices))
    assert not list(find_tight_four_bank_panels([[], [first], [third], [fourth]]))


@pytest.mark.parametrize(('banks', 'error'), [
    ([[], [], []], 'four banks'), ([['00'], ['0x'], [], []], 'digits'),
    ([['00'], [[0, 4]], [], []], '0..3'), ([['000'], ['000'], [], []], 'even'),
    ([['00'], ['0000'], [], []], 'same width'), ([['00'], [], [], []], 'heights'),
    ([['01', '03', '00'], [], [], []], 'orthogonal'),
])
def test_malformed_frames(banks, error):
    with pytest.raises(ValueError, match=error):
        screen_quaternary_four_banks(banks)
