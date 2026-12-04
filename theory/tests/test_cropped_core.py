from itertools import chain

import pytest

from theory.code.cropped_core import cropped_core
from theory.code.signed_birkhoff_walk import MAX_M, run_walk


def sylvester(order):
    return [[(-1) ** (i & j).bit_count() for j in range(order)] for i in range(order)]


def dense_sign_energy(rows):
    return sum(sum(x*y for x, y in zip(a, b)) ** 2
               for i, a in enumerate(rows) for j, b in enumerate(rows) if i != j)


@pytest.mark.parametrize(('h', 'n', 'energy'), [(16, 12, 32), (32, 28, 400), (16, 8, 0),
                                              (8, 8, 0), (32, 8, 0)])
def test_crop_repair_matches_both_dense_grams_and_supplies_walk_state(h, n, energy):
    source = sylvester(h)
    original = [row[:] for row in source]
    state, audit = cropped_core(source, n)
    assert source == original
    assert audit['source_certificate']['row_gram_checked']
    assert audit['source_certificate']['column_gram_checked']
    rows = [[1] * n] + [[1] + [2*x - 1 for x in row] for row in state.rows()]
    assert all(sum(v) == 0 for v in chain(rows[1:], list(zip(*rows))[1:]))
    raw = [row[:n] for row in source[:n]]
    changed = sum(a != b for p, q in zip(raw, rows) for a, b in zip(p, q))
    assert audit['changed_entries'] == changed
    assert audit['raw_sign_gram_energy'] == dense_sign_energy(raw) <= n*n*(h-n)
    assert dense_sign_energy(rows) == dense_sign_energy(list(zip(*rows))) == 16 * energy
    assert audit['final_sign_gram_energy'] == 16*state.energy == 16*energy
    assert audit['flip_operations'] >= changed
    assert run_walk(n // 4, steps=0, initial_rows=state.rows())['final_energy'] == energy
    if energy:
        assert audit['column_transfers'] > 0 and audit['hadamard_certificate'] is None
    else:
        assert audit['hadamard_certificate']['column_gram_checked']
        assert audit['hadamard_certificate']['row_gram_checked']


def test_asymmetric_nonleading_minor_and_undone_flips():
    h, n = 32, 28
    source = sylvester(h)
    rows = [0, *range(2, h), 1]
    cols = [0, *range(h-1, 0, -1)]
    permuted = [[source[i][j] for j in cols] for i in rows]
    state, audit = cropped_core(permuted, n)
    assert state.audit()
    actual = [[1]*n] + [[1] + [2*x-1 for x in row] for row in state.rows()]
    assert dense_sign_energy(actual) == 16*state.energy
    assert cropped_core(permuted, n)[1] == audit
    _, standard = cropped_core(source, n)
    assert standard['changed_entries'] < standard['flip_operations']


@pytest.mark.parametrize('n', [True, 4, 7, 10, 20])
def test_unsupported_targets(n):
    with pytest.raises(ValueError, match='target order'):
        cropped_core(sylvester(16), n)


@pytest.mark.parametrize(('bad', 'message'), [('shape', 'square'), ('float', 'integer signs'),
                                              ('boolean', 'integer signs'), ('zero', 'integer signs'),
                                              ('row border', 'all-one'), ('column border', 'all-one'),
                                              ('outside minor', 'Gram')])
def test_source_must_be_genuine_before_cropping(bad, message):
    source = sylvester(16)
    if bad == 'shape':
        source[-1].pop()
    elif bad == 'row border':
        source[0][-1] = -1
    elif bad == 'column border':
        source[-1][0] = -1
    else:
        source[-1][-1] = {'boolean': True, 'float': 1.0, 'zero': 0,
                           'outside minor': -source[-1][-1]}[bad]
    with pytest.raises(ValueError, match=message):
        cropped_core(source, 12)


def test_source_size_checked_before_dense_verification():
    with pytest.raises(ValueError, match='budget'):
        cropped_core([[]] * (4*MAX_M + 1), 8)


def test_spread_repairs_cover_both_shores_and_keep_the_seed_regular():
    source = sylvester(64)
    state, balanced = cropped_core(source, 60, balance_edits=True)
    _, first_available = cropped_core(source, 60)
    assert state.audit()
    assert balanced['max_row_edits'] == balanced['max_column_edits'] == 2
    assert first_available['max_column_edits'] == 16
    assert balanced['final_sign_gram_energy'] == 16 * state.energy
    with pytest.raises(ValueError, match='boolean'):
        cropped_core(source, 60, balance_edits=1)


def test_walsh_prefix_quantiles_on_both_axes():
    import numpy as np

    residues = {j*j % 11 for j in range(1, 11)}
    outer = [[1]*12] + [[1] + [1 if (i-j) % 11 in residues else -1 for j in range(11)]
                         for i in range(11)]
    t, d = 32, 52
    walsh = np.array(sylvester(t))
    source = np.kron(outer, walsh)
    total = len(source)
    assert np.array_equal(source @ source.T, total * np.eye(total))
    rows = list(range(d, total))
    cols = [(j + 2*t) % total for j in rows]
    crop = source[np.ix_(rows, cols)]
    n = len(crop)
    for gram, labels in ((crop @ crop.T, rows), (crop.T @ crop, cols)):
        prefix_magnitudes = abs(walsh[:, :d % t].sum(axis=1))
        for i, label in enumerate(labels):
            errors = [abs(gram[i, j]) for j in range(n) if j != i]
            assert max(errors) <= d
            assert sum(errors) >= 12 * int(prefix_magnitudes[1:].sum()) - d*d
            for k in range(1, 6):
                block = 2**k
                allowed = min(n % block, (-n) % block)
                assert sum(x > allowed for x in errors) <= total // block
                for j, other in enumerate(labels):
                    if i != j and (label - other) % block:
                        assert abs(gram[i, j]) <= allowed

    # Exact Walsh-prefix recursion, without dividing by the group order.
    masses = [int(abs(walsh[:, :r].sum(axis=1)).sum()) for r in range(t)]
    for r in range(1, t):
        power = 1 << (r.bit_length() - 1)
        smaller = r - power
        assert masses[r] == t + masses[smaller] - smaller * (t // power)


def test_exact_margin_repair_confines_extra_edits_to_reserved_lines():
    import numpy as np

    source = np.array(sylvester(256))
    rows = np.arange(12, 256)
    cols = (rows + 32) % 256
    crop = source[np.ix_(rows, cols)]
    crop = crop * crop[0, :] * crop[:, [0]] * crop[0, 0]
    original = crop[1:, 1:] > 0
    working = original.copy()
    size = len(working)
    target = len(crop) // 2 - 1
    rng = np.random.default_rng(17)
    reserve_rows, reserve_cols = (np.sort(rng.choice(size, 80, replace=False)) for _ in range(2))
    ordinary_rows = np.setdiff1d(np.arange(size), reserve_rows)
    ordinary_cols = np.setdiff1d(np.arange(size), reserve_cols)

    def fix_rows(matrix, row_ids, allowed_cols):
        load = np.zeros(size, dtype=int)
        for i in row_ids:
            need = target - int(matrix[i].sum())
            if not need:
                continue
            candidates = allowed_cols[matrix[i, allowed_cols] != (need > 0)]
            assert len(candidates) >= abs(need)
            selected = candidates[np.argsort(load[candidates], kind="stable")[:abs(need)]]
            matrix[i, selected] = need > 0
            load[selected] += 1

    fix_rows(working, ordinary_rows, reserve_cols)
    fix_rows(working.T, ordinary_cols, reserve_rows)
    fix_rows(working, reserve_rows, reserve_cols)
    discrepancy = working.sum(axis=0) - target
    transfer_counts = np.zeros(size, dtype=int)
    while np.any(discrepancy):
        a = np.flatnonzero(discrepancy > 0)[0]
        b = np.flatnonzero(discrepancy < 0)[0]
        eligible = reserve_rows[working[reserve_rows, a] & ~working[reserve_rows, b]]
        assert len(eligible)
        i = eligible[transfer_counts[eligible].argmin()]
        working[i, a], working[i, b] = False, True
        discrepancy[a] -= 1
        discrepancy[b] += 1
        transfer_counts[i] += 1

    changed = original != working
    assert np.any(changed)
    for axis, ordinary in ((1, ordinary_rows), (0, ordinary_cols)):
        assert np.all(working.sum(axis=axis) == target)
        actual = changed.sum(axis=axis)
        required = abs(original.sum(axis=axis) - target)
        assert np.array_equal(actual[ordinary], required[ordinary])
        assert actual.max() <= 12


def test_two_width_matching_repairs_prescribe_the_entire_cycle_gram():
    # Each matching in the six-cycle has edges joining different matched pairs.
    matchings = (
        {(0, 1): 28, (2, 3): -12, (4, 5): 0},
        {(1, 2): 4, (3, 4): -20, (0, 5): 16},
    )
    target = matchings[0] | matchings[1]
    walsh = sylvester(4)
    columns = [[] for _ in range(6)]

    def append_block(length, requests):
        representative = list(range(6))
        orientation = [1] * 6
        for (i, j), sign in requests.items():
            if sign:
                representative[j] = i
                orientation[j] = sign

        neighbors = {group: set() for group in representative}
        for i, j in target:
            a, b = representative[i], representative[j]
            if a != b:
                neighbors[a].add(b)
                neighbors[b].add(a)
        colors = {}
        for group, adjacent in neighbors.items():
            forbidden = {colors[v] for v in adjacent if v in colors}
            colors[group] = next(c for c in range(4) if c not in forbidden)

        for j, group in enumerate(representative):
            word = walsh[colors[group]] * (length // 4)
            columns[j].extend(orientation[j] * value for value in word)

    for matching in matchings:
        signs = {edge: (value > 0) - (value < 0) for edge, value in matching.items()}
        append_block(16, {e: signs[e] if abs(v) >= 16 else 0 for e, v in matching.items()})
        for digit in (4, 8):
            active = {e: signs[e] if (abs(v) % 16) & digit else 0
                      for e, v in matching.items()}
            append_block(16, {e: -sign for e, sign in active.items()})
            append_block(16 + digit, active)

    assert all(len(col) == 184 and set(col) <= {-1, 1} for col in columns)
    actual = {(i, j): sum(a*b for a, b in zip(columns[i], columns[j])) for i, j in target}
    assert actual == target


def test_three_designated_columns_are_orthogonal_to_the_entire_repaired_crop():
    import numpy as np

    # Delete twelve rows and columns from H_1024, preserving the cropped
    # positions of all 552 frozen rows. The other 460 rows host six passes.
    n = 1012
    labels = np.arange(12, 1024)
    parity = np.array([1 - 2 * (i.bit_count() % 2) for i in range(1024)])
    crop = parity[labels[:, None] & labels]
    from theory.code.online_column_repair import OnlineColumnRepair

    designated = np.array([2, 17, 61])
    rng = np.random.default_rng(719)
    frozen = np.sort(rng.choice(n, 552, replace=False))
    reserved = np.setdiff1d(np.arange(n), frozen)
    words = np.array(sylvester(4))
    libraries = {length: np.tile(words, (1, length // 4)) for length in (8, 12)}
    repair = OnlineColumnRepair(crop[frozen], 3, 8, 7, libraries)
    for col in designated:
        repair.activate(col)
    corrected = crop.copy()
    corrected[reserved] = repair.reserve
    assert set(np.unique(corrected)) == {-1, 1}
    np.testing.assert_array_equal(corrected[frozen], crop[frozen])
    desired = np.zeros((len(designated), n), dtype=int)
    desired[np.arange(len(designated)), designated] = n
    assert np.any(crop[:, designated].T @ crop != desired)
    np.testing.assert_array_equal(corrected[:, designated].T @ corrected, desired)
