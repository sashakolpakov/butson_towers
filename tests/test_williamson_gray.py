"""Full-census differential checks of incremental search and early rejection."""
import shutil
import json
from pathlib import Path
import subprocess
import sys

import pytest

from experiments.scalar_lift import williamson_quotient as quotient


@pytest.mark.skipif(shutil.which('c++') is None, reason='C++17 compiler unavailable')
@pytest.mark.parametrize('p,m', [(7,6), (19,6), (31,6), (37,12)])
def test_gray_and_reference_complete_searches_have_identical_sources(tmp_path, p, m):
    records = [quotient.run(p, m, tmp_path/kernel, mode='enumerate', kernel=kernel, seconds=30)
               for kernel in ('reference', 'gray')]
    for r in records:
        assert r['chart_exhausted'] and r['phase'] == 'exhausted'
        assert r['legacy_oracle_comparisons'] == r['axis_words_visited']
    for key in ('axis_words_visited', 'first_sign_passed', 'row_count_passed',
                'canonical_row_survivors', 'verified_sources'):
        assert records[0][key] == records[1][key]
    def sources(r):
        return {(tuple(w['axes']), tuple(w['signs'])) for w in r['independent_source_checks']}
    assert sources(records[0]) == sources(records[1])
    polynomial = json.loads((tmp_path/'gray'/'sign-polynomial.json').read_text())
    assert len(polynomial['linear']) == 2*((p-1)//m-1)
    assert len(polynomial['quadratic_row_major']) == len(polynomial['linear'])**2


def test_gray_rejects_random_mode(tmp_path):
    with pytest.raises(ValueError):
        quotient.run(19,6,tmp_path/'bad',kernel='gray',mode='random')


def test_independent_literal_W919_sign_polynomial():
    root = Path(quotient.__file__).resolve().parents[2]
    subprocess.run([sys.executable, '-B', str(root/'scripts/check_w919_sign_polynomial.py'),
                    '--check', str(root/'certificates/scalar-lift/w919-literal-sign-polynomial.json')],
                   check=True, capture_output=True)
