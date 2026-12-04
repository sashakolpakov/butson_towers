"""Independent block controls and strict scope/budget gates for Scarpis."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from sympy import integer_nthroot, isprime, primerange

from theory.code import scarpis_extension as scarpis


def independent_block_construction(core):
    """Assemble the normalized input and permutation blocks, without entry()."""
    q = len(core)
    normalized = np.block([
        [np.ones((1, 1), dtype=np.int64), np.ones((1, q), dtype=np.int64)],
        [np.ones((q, 1), dtype=np.int64), core],
    ])
    block_rows = [np.kron(normalized[1:], np.ones((1, q), dtype=np.int64))]
    identity = np.eye(q, dtype=np.int64)
    for r in range(q):
        blocks = [np.tile(core[r], (q, 1))]
        for i in range(q):
            permutation = identity[(i * r + np.arange(q)) % q]
            blocks.append(permutation @ core)
        block_rows.append(np.hstack(blocks))
    return np.vstack(block_rows)


@pytest.mark.parametrize('prime', [3, 7, 11, 19])
def test_full_small_integer_grams_and_independent_block_recipe(prime):
    endpoint = scarpis.ImplicitScarpisEndpoint(prime)
    expected = independent_block_construction(endpoint.core)
    actual = endpoint.dense()
    assert np.array_equal(actual, expected)
    assert np.all(abs(actual) == 1)
    assert np.array_equal(expected @ expected.T,
                          endpoint.order * np.eye(endpoint.order, dtype=np.int64))
    for i in range(endpoint.order):
        assert np.array_equal(endpoint.row(i), expected[i])
    for i in range(min(endpoint.order, 20)):
        for j in range(endpoint.order):
            assert endpoint.entry(i, j) == expected[i, j]
    assert endpoint.proof()['full_dense_endpoint_Gram_checked']


def test_forward_map_also_accepts_an_independently_supplied_hadamard_core():
    # Normalized Sylvester H8, rather than the default Paley H8 representative.
    hadamard = np.array([[(-1) ** ((i & j).bit_count()) for j in range(8)]
                         for i in range(8)], dtype=np.int64)
    original = hadamard[1:, 1:].copy()
    endpoint = scarpis.ImplicitScarpisEndpoint(7, original)
    original[0, 0] *= -1
    matrix = endpoint.dense()
    assert np.array_equal(matrix @ matrix.T, 56 * np.eye(56, dtype=np.int64))
    assert not endpoint.core.flags.writeable
    assert 'Supplied' in endpoint.source_proof['source']


@pytest.mark.parametrize('q', [3, 7, 11])
def test_symmetric_scarpis_formula_matches_the_permuted_endpoint(q):
    endpoint = scarpis.ImplicitScarpisEndpoint(q)
    squares = {x * x % q for x in range(1, q)}
    field = np.arange(q)
    f = np.array([1 if x in squares else -1 for x in field])
    finite, inner = np.meshgrid(field, field, indexing='ij')
    outer = finite.ravel()
    inner = inner.ravel()
    border = f[(-field[:, None] - outer) % q]
    middle = f[(outer[:, None] * outer - inner[:, None] - inner) % q]
    matrix = np.block([[np.ones((q, q), dtype=np.int64), border],
                       [border.T, middle]])
    columns = np.concatenate(((-field) % q, (1 + (-outer) % q) * q + (-inner) % q))
    assert np.array_equal(matrix, endpoint.dense()[:, columns])
    assert np.array_equal(matrix, matrix.T)
    assert np.array_equal(matrix @ matrix, endpoint.order * np.eye(endpoint.order, dtype=np.int64))


@pytest.mark.parametrize(('q', 'depth'), [(3, 4), (7, 2)])
def test_symmetry_at_each_level_of_spences_paley_recurrence(q, depth):
    residues = {k * k % q for k in range(1, q)}
    chi = np.array([0] + [1 if k in residues else -1 for k in range(1, q)])
    field = np.arange(q)
    core = chi[(field - field[:, None]) % q]
    ones = np.ones((1, q), dtype=np.int64)
    conference = np.block([[np.zeros((1, 1), dtype=np.int64), ones], [-ones.T, core]])
    identity = np.eye(q, dtype=np.int64)
    inversion = identity[(-field) % q]
    signed_inversion = np.zeros_like(conference)
    signed_inversion[0, 0] = -1
    signed_inversion[1:, 1:] = inversion
    u = np.eye(q + 1, dtype=np.int64)
    v = conference
    all_ones = np.ones_like(core)
    for r in range(depth + 1):
        perm = np.argmax(abs(signed_inversion), axis=0)
        signs = signed_inversion[perm, np.arange(len(perm))]
        matrix = (u + v)[:, perm] * signs
        assert np.all(abs(matrix) == 1)
        assert np.array_equal(matrix, matrix.T)
        assert np.array_equal(matrix @ matrix, matrix.shape[0] * np.eye(len(matrix), dtype=np.int64))
        if r < depth:
            if r % 2 == 0:
                u, v = np.kron(u, all_ones) + np.kron(v, core), np.kron(v, identity)
            else:
                u, v = np.kron(u, identity), np.kron(v, all_ones) + np.kron(u, core)
            signed_inversion = np.kron(signed_inversion, inversion)


def test_second_tower_stage_beyond_the_scarpis_and_manuscript_orders():
    p = 283
    assert 106008 == 8 * 7 * 3 * 631
    for r in (2, 8):
        n = (p + 1) * p ** r
        first = (p - 1) // 2
        second = p ** r + 2 * sum(p ** j for j in range(r))
        assert n % 8 == 4 and n % 631 != 0
        assert n % 7 == 1 and (4 * n + 1) % 7 not in {i * i % 7 for i in range(7)}
        assert n // 2 - 1 == first * second and first % 3 == 0 and second % 3 == 2
    assert p ** 2 * (p + 1) == 22_745_276


def test_spences_first_stage_at_the_composite_multiplier_35():
    # A skew Goethals-Seidel array of order 36 supplies the conference input.
    sequences = np.array([[1, -1, -1, -1, 1, -1, 1, 1, 1],
                          [1, -1, -1, -1, 1, 1, -1, -1, -1],
                          [1, 1, -1, 1, -1, -1, 1, -1, 1],
                          [1, 1, 1, -1, 1, 1, -1, 1, 1]])
    field = np.arange(9)
    a, b, c, d = sequences[:, (field - field[:, None]) % 9]
    reversal = (-field) % 9
    b, c, d = (matrix[:, reversal] for matrix in (b, c, d))
    skew = np.block([[a, b, c, d], [-b, a, -d, c],
                     [-c, d, a, -b], [-d, -c, b, a]])
    identity = np.eye(36, dtype=np.int64)
    assert np.array_equal(skew + skew.T, 2 * identity)
    assert np.array_equal(skew @ skew.T, 36 * identity)
    signs = skew[0]
    conference = signs[:, None] * (skew - identity) * signs
    assert np.all(conference[0, 1:] == 1)
    inner = np.eye(35, dtype=np.int64) + conference[1:, 1:]
    matrix = np.kron(identity, np.ones_like(inner)) + np.kron(conference, inner)
    assert matrix.shape == (1260, 1260) and np.all(abs(matrix) == 1)
    rows = [int.from_bytes(row, 'little') for row in np.packbits(matrix > 0, axis=1)]
    for i, row in enumerate(rows):
        assert all((row ^ other).bit_count() == 630 for other in rows[:i])


def test_composite_tower_progression_and_higher_stage_exclusion_at_one_order():
    moduli = (8, 5, 7, 13, 29, 631)
    p = 59_105_771
    assert isprime(p) and tuple(p % d for d in moduli) == (3, 1, 4, 10, 1, 1)
    s = 3 * p + 2
    n = s * (s + 1)
    assert n == 31_441_430_376_126_540
    assert s % 35 == 0 and n % 8 == 4 and n % 631 == 30
    assert (n - 1) % 29 == (n // 3 - 1) % 13 == 0
    assert pow(2 * n + 1, 14, 29) == 28
    for factor in (1, 2):
        for stage in range(2, n.bit_length()):
            t = int(integer_nthroot(n // factor, stage + 1)[0])
            assert n != factor * t ** stage * (t + 1)


@pytest.mark.parametrize('prime,order', [(43, 1892), (67, 4556)])
def test_large_examples_are_implicit_with_exact_row_controls(prime, order, monkeypatch):
    endpoint = scarpis.ImplicitScarpisEndpoint(prime)
    assert endpoint.order == order
    rows = np.vstack([endpoint.row(i) for i in (0, 1, prime, prime + 1, 2 * prime)])
    assert np.array_equal(rows @ rows.T, order * np.eye(5, dtype=np.int64))
    assert isinstance(endpoint.entry(np.int64(1), np.int64(2)), int)
    proof = endpoint.proof()
    assert proof['full_endpoint_Gram_verified_algebraically']
    assert not proof['dense_endpoint_allocated']
    assert not proof['full_dense_endpoint_Gram_checked']
    assert all(sample['value'] in (-1, 1) for sample in proof['literal_entry_samples'])
    def forbidden(*args, **kwargs):
        raise AssertionError('oversized endpoint reached allocation')
    monkeypatch.setattr(np, 'vstack', forbidden)
    with pytest.raises(ValueError, match='budget'):
        endpoint.dense()


@pytest.mark.parametrize('bad', [True, 3.0, -3, 1, 5, 9, 15, 27, 263])
def test_invalid_prime_parameters_fail_before_core_allocation(bad, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError('invalid field parameter reached allocation')
    monkeypatch.setattr(np, 'arange', forbidden)
    with pytest.raises(ValueError, match='prime|budget'):
        scarpis.ImplicitScarpisEndpoint(bad)


def test_corrupted_or_nonexact_sources_are_rejected():
    core, _ = scarpis.paley_core(7)
    for bad in (core.astype(float), core.astype(bool)):
        with pytest.raises(ValueError, match='exact integers'):
            scarpis.checked_core(bad, 7)
    with pytest.raises(ValueError, match='dimensions'):
        scarpis.checked_core(core[:, :-1], 7)
    bad = core.copy()
    bad[0, 0] = 0
    with pytest.raises(ValueError, match='sign'):
        scarpis.checked_core(bad, 7)
    bad = core.copy()
    bad[0] = bad[1]
    with pytest.raises(ValueError, match='Gram'):
        scarpis.checked_core(bad, 7)


def test_invalid_indices_and_resource_overrides_are_rejected_before_allocation(monkeypatch):
    endpoint = scarpis.ImplicitScarpisEndpoint(67)
    for bad in (True, False, np.bool_(True), 1.0, -1, endpoint.order):
        with pytest.raises(ValueError, match='index'):
            endpoint.entry(bad, 0)
        with pytest.raises(ValueError, match='index'):
            endpoint.entry(0, bad)
        with pytest.raises(ValueError, match='index'):
            endpoint.row(bad)
    def forbidden(*args, **kwargs):
        raise AssertionError('bad budget reached endpoint allocation')
    monkeypatch.setattr(np, 'vstack', forbidden)
    monkeypatch.setattr(np, 'concatenate', forbidden)
    for bad in (True, 0, -1, 513, 512.0):
        with pytest.raises(ValueError, match='budget'):
            endpoint.dense(maximum_order=bad)
    for bad in (True, 0, scarpis.MAXIMUM_ROW_ORDER + 1, 512):
        with pytest.raises(ValueError, match='budget'):
            endpoint.row(0, maximum_order=bad)


@pytest.mark.parametrize('prime', [43, 67])
def test_named_seed_exclusion_has_independent_finite_source_enumeration(prime):
    n = prime * (prime + 1)
    sources = set()
    for p in primerange(2, n // 2 + 1):
        q = int(p)
        while q <= n // 2:
            if q % 4 == 1:
                order = 2 * (q + 1)
                while order <= n:
                    sources.add(order)
                    order *= q
            q *= int(p)
    assert n not in sources
    report = scarpis.seed_obstructions(prime)
    assert report['outside_named_seed_and_product_grammar']
    assert report['two_adic_valuation'] == 2
    assert len(report['n_minus_one_factorization']) > 1
    assert len(report['half_n_minus_one_factorization']) > 1
    assert not scarpis.seed_obstructions(7)['outside_named_seed_and_product_grammar']


def test_progression_constants_really_have_all_three_required_residues():
    assert scarpis.SEPARATING_MODULUS == 8 * 5 * 631
    assert [scarpis.SEPARATING_RESIDUE % p for p in (8, 5, 631)] == [3, 2, 67]
    assert scarpis.seed_obstructions(67)['order'] == 4556


@pytest.mark.parametrize('prime', [3, 7, 11])
def test_packed_literal_matrix_matches_dense_hash_and_both_full_grams(prime):
    endpoint = scarpis.ImplicitScarpisEndpoint(prime)
    dense = endpoint.dense()
    proof = endpoint.packed_certificate()
    packed = np.array([list(bytes.fromhex(row)) for row in proof['literal_packed_rows_hex']],
                      dtype=np.uint8)
    expected_rows = np.packbits(dense > 0, axis=1, bitorder='little')
    expected_columns = np.packbits(dense.T > 0, axis=1, bitorder='little')
    assert np.array_equal(packed, expected_rows)
    assert proof['packed_rows_sha256'] == hashlib.sha256(expected_rows.tobytes()).hexdigest()
    assert proof['packed_columns_sha256'] == hashlib.sha256(expected_columns.tobytes()).hexdigest()
    assert proof['decoded_sign_rows_int8_sha256'] == hashlib.sha256(
        dense.astype(np.int8).tobytes()).hexdigest()
    decoded_bits = np.unpackbits(packed, axis=1, bitorder='little')[:, :endpoint.order]
    decoded = 2 * decoded_bits.astype(np.int64) - 1
    assert np.array_equal(decoded, dense)
    target = endpoint.order * np.eye(endpoint.order, dtype=np.int64)
    assert np.array_equal(decoded @ decoded.T, target)
    assert np.array_equal(decoded.T @ decoded, target)
    assert proof['full_row_and_column_integer_Grams_checked']
    assert proof['total_distinct_unordered_pairs_checked'] == endpoint.order * (endpoint.order - 1)
    assert proof['row_integer_Gram_entries_certified'] == endpoint.order ** 2
    assert proof['column_integer_Gram_entries_certified'] == endpoint.order ** 2
    assert not proof['dense_int64_endpoint_allocated']


def test_packed_order_and_pair_budgets_precede_allocations(monkeypatch):
    endpoint = scarpis.ImplicitScarpisEndpoint(71)  # Order 5112, beyond the hard cap.
    small = scarpis.ImplicitScarpisEndpoint(3)
    def forbidden(*args, **kwargs):
        raise AssertionError('invalid packed budget reached allocation')
    monkeypatch.setattr(np, 'empty', forbidden)
    monkeypatch.setattr(np, 'packbits', forbidden)
    monkeypatch.setattr(np, 'unpackbits', forbidden)
    with pytest.raises(ValueError, match='budget'):
        endpoint.packed_certificate()
    for bad in (True, 0, 5001, 5000.0):
        with pytest.raises(ValueError, match='budget'):
            small.packed_certificate(maximum_order=bad)
    for bad in (True, 0, scarpis.MAXIMUM_PACKED_PAIR_CHECKS + 1, 100):
        with pytest.raises(ValueError, match='budget'):
            small.packed_certificate(maximum_pair_checks=bad)
    with pytest.raises(ValueError, match='budget'):
        small.packed_certificate(maximum_order=11)


def test_packed_row_gram_rejects_a_changed_sign_row(monkeypatch):
    endpoint = scarpis.ImplicitScarpisEndpoint(3)
    original = endpoint.row
    def changed(index):
        row = original(index)
        if index == 0:
            row[0] *= -1
        return row
    monkeypatch.setattr(endpoint, 'row', changed)
    with pytest.raises(ValueError, match='packed row integer Gram'):
        endpoint.packed_certificate()


def test_packed_column_gram_is_actually_checked(monkeypatch):
    endpoint = scarpis.ImplicitScarpisEndpoint(3)
    original = np.unpackbits
    def changed(*args, **kwargs):
        bits = original(*args, **kwargs)
        bits[0, 0] ^= 1
        return bits
    monkeypatch.setattr(np, 'unpackbits', changed)
    with pytest.raises(ValueError, match='packed column integer Gram'):
        endpoint.packed_certificate()


def test_cli_writes_a_scoped_replay_to_a_temporary_directory(tmp_path):
    destination = tmp_path / 'scarpis-extension.json'
    run = subprocess.run([sys.executable, '-m', 'theory.code.scarpis_extension',
                          '--output', str(destination)],
                         capture_output=True, text=True, check=False,
                         cwd=Path(__file__).resolve().parents[2])
    assert run.returncode == 0, run.stderr
    report = json.loads(destination.read_text())
    assert report['world_new_order_claim'] is False
    assert [p['endpoint_order'] for p in report['dense_controls']] == [12, 56, 132, 380]
    assert all(p['full_dense_endpoint_Gram_checked'] for p in report['dense_controls'])
    assert [p['endpoint_order'] for p in report['implicit_examples']] == [1892, 4556]
    assert all(not p['dense_endpoint_allocated'] for p in report['implicit_examples'])
    assert all('packed_certificate' not in p for p in report['implicit_examples'])


def test_opt_in_cli_stores_small_packed_example_without_int64_endpoint(tmp_path):
    destination = tmp_path / 'packed-scarpis.json'
    run = subprocess.run([sys.executable, '-m', 'theory.code.scarpis_extension',
                          '--prime', '7', '--packed-certificates', '--output', str(destination)],
                         capture_output=True, text=True, check=False,
                         cwd=Path(__file__).resolve().parents[2])
    assert run.returncode == 0, run.stderr
    example = json.loads(destination.read_text())['implicit_examples'][0]
    packed = example['packed_certificate']
    assert packed['endpoint_order'] == 56
    assert len(packed['literal_packed_rows_hex']) == 56
    assert packed['full_row_and_column_integer_Grams_checked']
    assert not example['dense_endpoint_allocated']
    assert not packed['dense_int64_endpoint_allocated']


def test_optimized_python_keeps_prime_field_validation():
    run = subprocess.run([sys.executable, '-O', scarpis.__file__, '--prime', '27'],
                         capture_output=True, text=True, check=False)
    assert run.returncode != 0
    assert 'requires a prime' in run.stderr
    assert 'full_endpoint_Gram_verified_algebraically' not in run.stdout
