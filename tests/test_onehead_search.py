"""Complete conditional-axis and sign controls for the one-head search.

These controls include actual degree-17 deficient first-color constraints,
not only a typical full-rank sample. No success probability is inferred.
"""
import json
import shutil
import subprocess

import numpy as np
import pytest

from experiments.scalar_lift import hadamard_frame_search as frame


SMALL_CONFIG = {
    'p': 7, 'm': 3, 'mu': 2, 'field_degree': 1, 'field_modulus': 3,
    'inverse_columns': [5, 10, 11, 13], 'head_net': -1, 'tail_net': 1,
    'fixed_first_head_negative': True,
}


@pytest.fixture(scope='module')
def onehead_binary(tmp_path_factory):
    if not any(shutil.which(name) for name in ('c++', 'clang++', 'g++')):
        pytest.skip('C++17 compiler unavailable')
    return frame.build_native(tmp_path_factory.mktemp('onehead-native'))


def native_call(binary, table, columns, output, mode, *field_row):
    subprocess.run([str(binary), 'onehead', str(table), str(columns), str(output),
                    '0', '0', mode, *map(str, field_row)],
                   check=True, stdout=subprocess.DEVNULL)
    return json.loads(output.read_text())


def literal_rows(states, p, m, mu):
    """Expand residues independently of frame.expand and compressed tables."""
    result = np.zeros((4, p), dtype=np.int64)
    result[0, 0] = 1
    used, orbit = {0}, 1
    for x in range(1, p):
        if x in used:
            continue
        axis, negative = divmod(states[orbit], 2)
        y = x
        for phase in range(m):
            assert y not in used
            used.add(y)
            coordinate = 0 if axis == 0 else 1 + (axis - 1 + phase) % 3
            result[coordinate, y] = 1 - 2*negative
            y = y*mu % p
        assert y == x
        orbit += 1
    assert orbit == len(states) and len(used) == p
    return result


def test_onehead_small_exhaustion_matches_every_literal_axis_and_sign(onehead_binary, tmp_path):
    config = dict(SMALL_CONFIG)
    data = frame.chart(7, 3, 2)
    assert frame.validate_parity_map(data, config)['full_quadratic_coefficients_checked'] == 11
    table, columns, output = (tmp_path / n for n in ('table.bin', 'columns.bin', 'all.json'))
    frame.write_tables(table, data, -1, 1)
    frame.write_parity_map(columns, config)
    actual = native_call(onehead_binary, table, columns, output, 'exhaustive')
    expected_axes, expected_solutions = set(), set()
    # Every H=1 word has the first nonorigin head. Exhaust ALL tail colors
    # and ALL unfixed signs; the row sums select the required tail sign.
    for tail_color in (1, 2, 3):
        axes = (0, 0, tail_color)
        unsigned = literal_rows([2*a for a in axes], 7, 3, 2)
        if all(int(np.sum(unsigned*np.roll(unsigned, -s, axis=1))) % 2 == 0
               for s in range(1, 7)):
            expected_axes.add(axes)
        for tail_negative in (0, 1):
            states = (0, 1, 2*tail_color + tail_negative)
            literal = literal_rows(states, 7, 3, 2)
            if literal.sum(axis=1).tolist() != [-2, 1, 1, 1]:
                continue
            if all(int(np.sum(literal*np.roll(literal, -s, axis=1))) == 0
                   for s in range(1, 7)):
                expected_solutions.add(states)
    got_axes, got_solutions = set(), set()
    for row in actual['records']:
        axes = tuple([0] + [(row['colors'] >> (2*j)) & 3 for j in range(2)])
        got_axes.add(axes)
        got_solutions.update(tuple(2*a + ((negative >> i) & 1) for i, a in enumerate(axes))
                             for negative in row['negative_masks'])
    assert len(actual['records']) == len(got_axes) == 3
    assert got_axes == expected_axes
    assert got_solutions == expected_solutions == {(0, 1, 2), (0, 1, 4), (0, 1, 6)}
    # This also checks the actual sign frame, source palette, scale and H84.
    proof = frame.verify_endpoint(list(sorted(got_solutions)[0]), data, tmp_path / 'verified')
    assert proof['endpoint_order'] == 84
    assert proof['all_coefficient_pair_cross_and_endpoint_integer_Grams_verified']


@pytest.fixture(scope='module')
def target_inputs(tmp_path_factory):
    folder = tmp_path_factory.mktemp('onehead919-inputs')
    config = json.loads((frame.ROOT / 'certificates/scalar-lift/hadamard-frame-p919.json').read_text())
    data = frame.chart(config['p'], config['m'], config['mu'])
    frame.write_tables(folder/'table.bin', data, config['head_net'], config['tail_net'])
    frame.write_parity_map(folder/'columns.bin', config)
    return config, data, folder/'table.bin', folder/'columns.bin'


def every_w_direct(config, p, q):
    """Evaluate all w as ordinary arrays; no affine solve or packed recursion.

    Field inversion uses exponentiation, independent of the native Euclid
    implementation. Every color word is evaluated, including those rejected
    by the first-color constraint.
    """
    degree, polynomial = config['field_degree'], config['field_modulus']
    size = 1 << degree
    def mul(a, b):
        product = 0
        while b:
            if b & 1:
                product ^= a
            b >>= 1
            a <<= 1
            if a & size:
                a ^= polynomial
        return product
    def inverse(a):
        value, power = 1, size - 2
        while power:
            if power & 1:
                value = mul(value, a)
            a = mul(a, a)
            power >>= 1
        return value
    def linear(value):
        answer = 0
        for bit, column in enumerate(config['inverse_columns']):
            if value >> bit & 1:
                answer ^= column
        return answer
    if p:
        ip = inverse(p)
        constant = linear(p | (q << degree) | (ip << (3*degree)))
        slope = mul(q, ip)
        columns = [linear((1 << (2*degree+j)) | (mul(slope, 1 << j) << (3*degree)))
                   for j in range(degree)]
    else:
        constant = linear((q << degree) | (inverse(q) << (2*degree)))
        columns = config['inverse_columns'][3*degree:]
    w = np.arange(size, dtype=np.uint32)
    low = np.full(size, constant & ((1 << 64)-1), dtype=np.uint64)
    high = np.full(size, constant >> 64, dtype=np.uint64)
    for j, column in enumerate(columns):
        selected = ((w >> j) & 1).astype(np.uint64)
        low ^= selected * np.uint64(column & ((1 << 64)-1))
        high ^= selected * np.uint64(column >> 64)
    first = (low & np.uint64(3)) == 0
    good = first.copy()
    for orbit in range(1, 2*degree):
        word, shift = (low, 2*orbit) if 2*orbit < 64 else (high, 2*orbit-64)
        good &= ((word >> np.uint64(shift)) & np.uint64(3)) != 0
    actual = {int(z): int(low[z]) | (int(high[z]) << 64) for z in np.flatnonzero(good)}
    # Count the first-color fiber directly; no rank formula is trusted here.
    return actual, int(np.count_nonzero(first))


@pytest.mark.parametrize('p,q,rank,consistent,count', [
    (0, 1, 2, True, 4),
    (1, 2, 2, True, 5),
    (1, 44642, 1, False, 0),
    (2, 72539, 1, True, 13),
    (1, 128134, 1, True, 10),
])
def test_onehead919_complete_w_sets_and_deficient_constraints(
        onehead_binary, target_inputs, tmp_path, p, q, rank, consistent, count):
    config, data, table, columns = target_inputs
    expected, fiber_size = every_w_direct(config, p, q)
    assert len(expected) == count
    assert fiber_size == ((1 << (17-rank)) if consistent else 0)
    record = native_call(onehead_binary, table, columns, tmp_path/'pair.json', 'checkpair', p, q)
    assert record['all_w_checked'] == 131072
    assert record['complete_w_sets_equal']
    assert record['first_axis_rank'] == rank
    assert record['first_axis_inconsistent'] is (not consistent)
    assert record['first_axis_affine_space_size'] == fiber_size
    assert {row['w']: row['color_bits'] for row in record['points']} == expected
    # Every emitted full color word also passes literal unsigned correlation
    # parity at all nonzero shifts, not only the native compressed equations.
    for colors in expected.values():
        axes = [0] + [(colors >> (2*j)) & 3 for j in range(34)]
        assert axes[1] == 0 and all(axes[i] != 0 for i in range(2, 35))
        literal = literal_rows([2*a for a in axes], 919, 27, 207)
        assert all(int(np.sum(literal*np.roll(literal, -s, axis=1))) % 2 == 0
                   for s in range(1, 919))


@pytest.mark.parametrize('bad_row', [(0, 0), (131072, 1), (1, 131072)])
def test_onehead_pair_rejects_invalid_field_coordinates(
        onehead_binary, target_inputs, tmp_path, bad_row):
    _config, _data, table, columns = target_inputs
    run = subprocess.run([str(onehead_binary), 'onehead', str(table), str(columns),
                          str(tmp_path/'bad.json'), '0', '0', 'checkpair', *map(str, bad_row)],
                         capture_output=True, text=True)
    assert run.returncode != 0
    assert not (tmp_path/'bad.json').exists()


@pytest.mark.parametrize('changed', [{'head_net': 0}, {'fixed_first_head_negative': False}, {'tail_net': -1}])
def test_onehead_rejects_wrong_dc_or_sign_metadata(onehead_binary, tmp_path, changed):
    config = {**SMALL_CONFIG, **changed}
    table, columns, output = (tmp_path/n for n in ('table.bin', 'columns.bin', 'bad.json'))
    frame.write_tables(table, frame.chart(7, 3, 2), config['head_net'], config['tail_net'])
    frame.write_parity_map(columns, config)
    run = subprocess.run([str(onehead_binary), 'onehead', str(table), str(columns), str(output),
                          '0', '0', 'exhaustive'], capture_output=True, text=True)
    assert run.returncode != 0
    assert not output.exists()
