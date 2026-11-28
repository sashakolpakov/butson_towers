"""Complete literal controls for direct parity/S3 identity Williamson streams."""
import itertools
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from experiments.scalar_lift import williamson_axis_native as legacy
from experiments.scalar_lift import williamson_symmetry as symmetry


@pytest.fixture(scope='module')
def direct_binary(tmp_path_factory):
    compiler = shutil.which('c++')
    if not compiler:
        pytest.skip('C++17 compiler unavailable')
    source = Path(__file__).resolve().parents[1]/'experiments/scalar_lift/williamson_identity_quotient.cpp'
    binary = tmp_path_factory.mktemp('identity-direct')/'engine'
    subprocess.run([compiler, '-O3', '-std=c++17', str(source), '-o', str(binary)], check=True)
    return binary


def canonical_tail(axes):
    labels = {0: 0}
    out = []
    for a in axes:
        if a not in labels:
            labels[a] = len(labels)
        out.append(labels[a])
    return tuple(out)


def raw_parity_words(n):
    words = set()
    for tail in itertools.product(range(4), repeat=n-1):
        axes = (0, *tail)
        counts = [axes.count(a) for a in range(4)]
        if counts[0] % 2 == 1 and all(counts[a] % 2 == 0 for a in [1, 2, 3]):
            words.add(canonical_tail(axes))
    return words


def literal_geometry(p, m, mu):
    used = {0}
    index = [-1]*p
    representatives = []
    for r in range(1, p):
        if r in used:
            continue
        i = len(representatives)
        representatives.append(r)
        x = r
        for _ in range(m):
            assert x not in used
            used.add(x)
            index[x] = i
            x = x*mu % p
        assert x == r
    assert len(used) == p
    return index, representatives


def literal_evaluate(axes, p, m, index, representatives):
    # Recover forced signs from literal axis coincidences at every residue;
    # no compressed search coefficients or forced-sign helper is imported.
    signs = []
    for shift in representatives:
        absolute = sum(axes[index[x]] == axes[index[(x+shift) % p]]
                       for x in range(1, p) if (x+shift) % p)
        assert absolute % 2 == 1
        signs.append(1-2*((absolute+1)//2 % 2))
    rows = np.ones((4, p), dtype=np.int64)
    for x in range(1, p):
        i = index[x]
        for j in range(4):
            rows[j, x] = signs[i]*(1-2*(j == axes[i]))
    sums = tuple(map(int, rows.sum(axis=1)))
    correlations = [int(np.sum(rows*np.roll(rows, -s, axis=1))) for s in range(p)]
    return tuple(signs), rows, sums, correlations


def residue_canonical(axes, signs, p, index, representatives):
    for u in representatives:
        op = [index[u*r % p] for r in representatives]
        if axes[op[0]] == 0 and signs[op[0]] == -1:
            if canonical_tail([axes[j] for j in op]) < axes:
                return False
    return True


def prepare(tmp_path, p, m, mu):
    data = symmetry.chart(p, m, 'identity', mu)
    target = [1+m, *([1-m]*3)]
    path = tmp_path/'input.txt'
    path.write_bytes(legacy.serialize(symmetry.coefficient_record(data), [target]))
    return path


def run(binary, source, output, *, maxwords=0, start=0, fingerprint='literal-unit-control', check=True):
    proc = subprocess.run([str(binary), str(source), str(output), '10', str(maxwords), str(start), fingerprint],
                          text=True, capture_output=True, check=check)
    if not check:
        return proc
    return json.loads((output/'status.json').read_text())


def read_words(output, n):
    records = [json.loads(s) for s in (output/'axis-words.jsonl').read_text().splitlines()]
    axes = [tuple(((r['x'] >> i) & 1)+2*((r['y'] >> i) & 1) for i in range(n)) for r in records]
    return records, axes


@pytest.mark.parametrize('p,m,mu,sources', [(3, 2, 2, 1), (13, 4, 5, 1), (31, 6, 6, 0)])
def test_complete_stream_and_literal_sources(direct_binary, tmp_path, p, m, mu, sources):
    n = (p-1)//m
    source = prepare(tmp_path, p, m, mu)
    output = tmp_path/'complete'
    status = run(direct_binary, source, output)
    records, axes = read_words(output, n)
    expected = raw_parity_words(n)
    assert len(axes) == len(set(axes)) == len(expected)
    assert set(axes) == expected
    assert [r['cursor'] for r in records] == list(range(len(expected)))
    index, representatives = literal_geometry(p, m, mu)
    target = (1+m, *([1-m]*3))
    first_pass = row_pass = canonical_pass = 0
    expected_sources = set()
    for record, word in zip(records, axes):
        signs, rows, sums, correlations = literal_evaluate(word, p, m, index, representatives)
        assert record['negative'] == sum((s < 0) << i for i, s in enumerate(signs))
        if signs[0] != -1:
            continue
        first_pass += 1
        if sums != target:
            continue
        row_pass += 1
        if not residue_canonical(word, signs, p, index, representatives):
            continue
        canonical_pass += 1
        if correlations == [4*p]+[0]*(p-1):
            expected_sources.add((word, signs))
    assert status['first_negative_passed'] == first_pass
    assert status['exact_row_count_passed'] == row_pass
    assert status['residue_canonical_passed'] == canonical_pass
    assert status['verified_witness_observations'] == len(expected_sources) == sources
    assert status['words_visited'] == status['total_direct_words'] == len(expected)
    assert status['chart_exhausted'] and status['phase'] == 'exhausted'
    assert status['legacy_oracle_checks'] >= 128+len(expected)
    witness_path = output/'witnesses.jsonl'
    actual = set()
    if witness_path.exists():
        for line in witness_path.read_text().splitlines():
            witness = json.loads(line)['source']
            word = tuple(witness['axes'])
            signs, rows, sums, correlations = literal_evaluate(word, p, m, index, representatives)
            assert np.array_equal(witness['rows'], rows)
            assert tuple(witness['row_sums']) == sums == target
            assert witness['all_integer_correlations'] == correlations == [4*p]+[0]*(p-1)
            assert witness['all_expanded_shifts_verified'] and not witness['new_order_claimed']
            actual.add((word, tuple(witness['signs'])))
    assert actual == expected_sources


def test_complete_generator_controls_include_rank_zero_and_dependent_planes(direct_binary, tmp_path):
    output = tmp_path/'generators.json'
    subprocess.run([str(direct_binary), '--self-test-generators', str(output)], check=True)
    report = json.loads(output.read_text())
    assert report['complete_small_generator_sets_equal']
    for row in report['cases']:
        n = row['nonzero_orbits']
        assert row['direct_parity_S3_words'] == len(raw_parity_words(n))
    assert [r['direct_parity_S3_words'] for r in report['cases']] == [1, 2, 11, 107, 1451]


def test_exact_cursor_resume_matches_uninterrupted_stream_and_rejects_wrong_identity(direct_binary, tmp_path):
    source = prepare(tmp_path, 31, 6, 6)
    full = tmp_path/'full'
    expected = run(direct_binary, source, full)
    resumed = tmp_path/'resumed'
    prefix = run(direct_binary, source, resumed, maxwords=4)
    assert prefix['next_cursor'] == prefix['words_visited'] == 4 and not prefix['chart_exhausted']
    before = (resumed/'axis-words.jsonl').read_bytes()
    for options in [dict(start=3), dict(start=4, fingerprint='different')]:
        failure = run(direct_binary, source, resumed, check=False, **options)
        assert failure.returncode != 0
        assert (resumed/'axis-words.jsonl').read_bytes() == before
    actual = run(direct_binary, source, resumed, start=4)
    assert (resumed/'axis-words.jsonl').read_bytes() == (full/'axis-words.jsonl').read_bytes()
    for key in ['next_cursor', 'words_visited', 'first_negative_passed', 'exact_row_count_passed',
                'residue_canonical_passed', 'verified_witness_observations', 'chart_exhausted']:
        assert actual[key] == expected[key]
    assert actual['session_words'] == 7
    suffix = run(direct_binary, source, tmp_path/'suffix', start=4)
    assert suffix['next_cursor'] == suffix['total_direct_words'] and suffix['first_cursor'] == 4
    assert not suffix['chart_exhausted']
