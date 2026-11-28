"""Exact residual C3 symmetry and a bounded, packed-sign Williamson pilot.

The equivalence here is only residue scaling and the coordinate three-cycle,
not full Hadamard monomial equivalence. A successful source receives the
independent expanded verifier. Every run is fresh; checkpoints preserve its
stream/cursor for audit, but this pilot does not implement automatic resume.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from math import isfinite
from pathlib import Path
import shutil
import subprocess

from . import williamson_symmetry as symmetry
from .williamson_axis_native import row_targets, serialize


def transformations(data):
    if data['action'] != 'C3':
        raise ValueError('C3 coordinate action required')
    result = []
    for orbit in data['orbits']:
        scale = orbit[0]
        for k in range(3):
            result.append(tuple((int(data['index'][scale*r[0] % data['p']]),
                                 (int(data['phase'][scale*r[0] % data['p']]) + k) % 3)
                                for r in data['orbits']))
    if len(set(result)) != 3*data['N']:
        raise ArithmeticError('effective symmetry action is not faithful')
    return result


def transform(axes, operation):
    return tuple(symmetry.rotate(axes[i], phase) for i, phase in operation)


def orbit_count(data):
    """Burnside count of all axis words, before source or sign-count equations."""
    group = transformations(data)
    fixed_sum = 0
    for operation in group:
        seen, fixed = set(), 1
        for start in range(data['N']):
            if start in seen:
                continue
            i, phase = start, 0
            while i not in seen:
                seen.add(i)
                j, delta = operation[i]
                phase = (phase + delta) % 3
                i = j
            if i != start:
                raise ArithmeticError('invalid position permutation')
            # Axis0 is always fixed; the other three are fixed only by net zero rotation.
            fixed *= 4 if phase == 0 else 1
        fixed_sum += fixed
    if fixed_sum % len(group):
        raise ArithmeticError('nonintegral Burnside count')
    return {'raw_axis_words': 4**data['N'], 'symmetry_operations': len(group),
            'axis_orbits': fixed_sum//len(group),
            'scope': 'Axis words modulo residue scaling and C3; no existence or full-equivalence claim.'}


def run(p, m, output, *, seconds=30, seed=20261127, mode='random', max_patterns=0,
        kernel='auto'):
    output = Path(output)
    if not isfinite(seconds) or seconds <= 0 or type(seed) is not int or not 0 <= seed < 2**64:
        raise ValueError('finite positive budget and uint64 seed required')
    if type(max_patterns) is not int or not 0 <= max_patterns < 2**64:
        raise ValueError('uint64 pattern limit required')
    if mode not in ('random', 'enumerate'):
        raise ValueError('mode must be random or enumerate')
    if kernel == 'auto':
        kernel = 'gray' if mode == 'enumerate' else 'reference'
    if kernel not in ('reference', 'gray') or (kernel == 'gray' and mode != 'enumerate'):
        raise ValueError('gray kernel requires enumeration; reference supports either mode')
    data = symmetry.chart(p, m, 'C3')
    if data['N'] > 31:
        raise ValueError('packed pilot supports at most31 nonzero orbits')
    output.mkdir(parents=True, exist_ok=False)
    frozen = output/'frozen'
    frozen.mkdir()
    files = ('williamson_quotient.cpp', 'williamson_axis_native.cpp',
             'williamson_quotient.py', 'williamson_axis_native.py', 'williamson_symmetry.py')
    for name in files:
        shutil.copy2(Path(__file__).with_name(name), frozen/name)
    if kernel == 'gray':
        shutil.copy2(Path(__file__).with_name('williamson_gray.cpp'), frozen/'williamson_gray.cpp')
    coefficients = symmetry.coefficient_record(data)
    (frozen/'coefficients.json').write_text(json.dumps(coefficients, indent=2)+'\n')
    (frozen/'input.txt').write_bytes(serialize(coefficients, row_targets(coefficients)))
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(frozen.iterdir())}
    spec = {'p': p, 'm': m, 'mu': data['mu'], 'mode': mode, 'seed': seed,
            'seconds': seconds, 'max_patterns': max_patterns, 'source_sha256': hashes,
            'symmetry': orbit_count(data), 'random_sampling': 'Uniform gauge-box draws; quotient representatives are not uniform.',
            'complete_chart_search_requires': 'mode enumerate and chart_exhausted true',
            'resume_implemented': False}
    spec['kernel'] = kernel
    fingerprint = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()
    (output/'specification.json').write_text(json.dumps(spec, indent=2)+'\n')
    compiler = shutil.which('c++')
    if compiler is None:
        raise RuntimeError('C++17 compiler required')
    source = frozen/('williamson_gray.cpp' if kernel == 'gray' else 'williamson_quotient.cpp')
    subprocess.run([compiler, '-O3', '-std=c++17', str(source),
                    '-o', str(frozen/'engine')], check=True)
    command = [str(frozen/'engine'), str(frozen/'input.txt'), str(output), str(seconds),
               str(seed), mode, str(max_patterns), fingerprint]
    (output/'command.json').write_text(json.dumps(command, indent=2)+'\n')
    subprocess.run(command, check=True)
    report = json.loads((output/'status.json').read_text())
    if report['fingerprint'] != fingerprint:
        raise ArithmeticError('pilot fingerprint differs')
    checked = []
    if (output/'witnesses.jsonl').exists():
        for line in (output/'witnesses.jsonl').read_text().splitlines():
            witness = json.loads(line)
            proof = symmetry.verify_source(witness['rows'], data)
            checked.append({'axes': witness['axes'], 'signs': witness['signs'], 'proof': proof})
    if len(checked) != report['verified_sources']:
        raise ArithmeticError('independent witness count differs')
    report['independent_source_checks'] = checked
    report['symmetry'] = spec['symmetry']
    report['source_sha256'] = hashes
    report['engine_sha256'] = hashlib.sha256((frozen/'engine').read_bytes()).hexdigest()
    report['endpoint_constructed'] = False
    (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p', type=int, default=919)
    parser.add_argument('--m', type=int, default=54)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=30)
    parser.add_argument('--seed', type=int, default=20261127)
    parser.add_argument('--mode', choices=('random', 'enumerate'), default='random')
    parser.add_argument('--max-patterns', type=int, default=0)
    parser.add_argument('--kernel', choices=('auto', 'reference', 'gray'), default='auto',
                        help='auto uses exact incremental Gray updates for enumeration')
    args = parser.parse_args(argv)
    result = run(args.p, args.m, args.output, seconds=args.seconds, seed=args.seed,
                 mode=args.mode, max_patterns=args.max_patterns, kernel=args.kernel)
    print(json.dumps({key: result[key] for key in ('phase', 'seconds', 'axis_words_visited',
          'row_count_passed', 'canonical_row_survivors', 'verified_sources', 'symmetry')}, indent=2))


if __name__ == '__main__':
    main()
