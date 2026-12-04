import random

import pytest

from theory.code.signed_gram_threshold import (
    both_grams, energy, repair_threshold, run_replay,
    support_bound_control, transpose,
)


def sylvester_masks(order):
    return tuple(sum(int((i & j).bit_count() % 2 == 0) << j
                     for j in range(order)) for i in range(order))


def test_unnormalized_one_entry_replay():
    result = run_replay()
    assert len(result['controls']) == 15
    assert result['all_controls_passed']
    assert not result['general_hadamard_existence_proved']


def test_order_twelve_equality_repair_all_entries():
    # Literal normalized Paley-11 border, encoded with +1 bits.
    # This is the same fixture previously obtained through the two game modules;
    # both Gram products are checked below before any perturbation.
    original = (4095, 1141, 2281, 467, 933, 1865,
                3729, 3363, 2631, 1167, 2333, 571)
    original = tuple((row ^ ((1 << 12)-1) if i % 2 else row) ^ 0x739
                     for i, row in enumerate(original))
    both_grams(original)
    for i in range(12):
        for j in range(12):
            altered = list(original)
            altered[i] ^= 1 << j
            result = repair_threshold(altered)
            assert result['rows'] == original
            assert result['initial_energy'] == 88
            assert result['changed_entry'] == (i, j)


def test_support_commutation_bound_for_general_sign_matrices():
    rng = random.Random(38173)
    for n in (4, 8, 12, 16):
        for _ in range(30):
            rows = tuple(rng.randrange(1 << n) for _ in range(n))
            report = support_bound_control(rows)
            assert report['inequality_verified']
            assert report['energy'] == energy(transpose(rows))
            assert report['energy'] == 0 or report['energy'] >= 8*(n-1)


def test_exact_hadamard_and_outside_region_are_distinguished():
    rows = sylvester_masks(8)
    assert repair_threshold(rows)['changed_entry'] is None
    altered = list(rows)
    altered[0] ^= 3
    assert repair_threshold(altered)['status'] == 'outside_certified_threshold'
    assert repair_threshold((0,)*8)['status'] == 'outside_certified_threshold'


def test_two_entry_boundary_in_both_axes_and_at_the_excluded_energy():
    # Tensor the independent order-12 fixture with an order-8 Walsh matrix.
    base = (4095, 1141, 2281, 467, 933, 1865,
            3729, 3363, 2631, 1167, 2333, 571)
    block = sylvester_masks(8)
    original = tuple(sum((word if row >> j & 1 else word ^ 255) << (8*j)
                         for j in range(12)) for row in base for word in block)
    n = len(original)
    rng = random.Random(981433)
    col_signs = rng.getrandbits(n)
    original = tuple(row ^ col_signs ^ (((1 << n)-1) if rng.randrange(2) else 0)
                     for row in original)
    both_grams(original)
    cases = set()
    for _ in range(36):
        i, k = rng.sample(range(n), 2)
        j, l = rng.sample(range(n), 2)
        for cells in (((i,j), (i,l)), ((i,j), (k,j)), ((i,j), (k,l))):
            altered = list(original)
            for a, b in cells:
                altered[a] ^= 1 << b
            # Independent prediction from the signs on the four corners.
            same_line = cells[0][0] == cells[1][0] or cells[0][1] == cells[1][1]
            parity = ((original[i] ^ original[k]) & ((1 << j) | (1 << l))).bit_count()
            repairable = same_line or parity == 1
            expect = 16*(n-2) if repairable else 16*n
            assert energy(altered) == expect
            report = repair_threshold(altered)
            if repairable:
                assert report['rows'] == original
                assert report['changed_entries'] == tuple(sorted(cells))
            else:
                assert report['status'] == 'outside_certified_threshold'
            cases.add((same_line, repairable))
    assert cases == {(True, True), (False, True), (False, False)}


@pytest.mark.parametrize('rows', [(), (0,)*6, (-1,0,0,0), (16,0,0,0)])
def test_invalid_sign_encodings_are_rejected(rows):
    with pytest.raises(ValueError):
        repair_threshold(rows)
