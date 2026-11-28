"""Bounded W919/T919 comparison with exact controls and captured inputs.

Budgets apply separately to each native search and exclude compilation,
validation and controls. This is a feasibility pilot, not a queued campaign.
Run into a fresh directory. No timing or residual is an existence claim.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from math import isfinite
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

from . import hadamard_frame_search as frame
from . import williamson_axis_native as native
from . import williamson_quotient as quotient
from . import williamson_symmetry as symmetry
from .large_parity_map import DeterminantSampler


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


def rank_probe(config, *, count=64, seed=20261127):
    """Actual affine eliminations on a reproducible finite sample, not a rank formula."""
    data = frame.chart(config['p'], config['m'], config['mu'])
    sampler = DeterminantSampler(config, seed=seed)
    n = data['n'] - 1
    heads = {h for h in range(n+1) if h >= abs(config['head_net']) and
             n-h >= abs(config['tail_net']) and (h-config['head_net']) % 2 == 0 and
             (n-h-config['tail_net']) % 2 == 0}
    records = []
    for _ in range(count):
        axes = sampler.next_axes(heads=heads, first_head=True, max_draws=100000)
        if axes is None:
            raise RuntimeError('bounded rank sampler exhausted its draw budget')
        try:
            system = frame.affine_sign_system(axes, data, config['head_net'], config['tail_net'],
                                              int(config['fixed_first_head_negative']))
        except ValueError as exc:
            if str(exc) != 'inconsistent sign control':
                raise
            records.append({'axes': axes, 'consistent': False})
        else:
            records.append({'axes': axes, 'consistent': True,
                            'free_sign_bits': len(system['basis'])})
    return {'seed': seed, 'field_parameters_drawn': sampler.draws,
            'axis_patterns_checked': len(records),
            'free_sign_bits_histogram': dict(sorted(Counter(str(r['free_sign_bits'])
                                           for r in records if r['consistent']).items())),
            'inconsistent_patterns': sum(not r['consistent'] for r in records),
            'patterns': records,
            'scope': 'Finite first-head-gauged sample with exact support-count parity; not a universal rank claim.'}


def run(output, *, seconds=30, seed=20261127):
    if not isfinite(seconds) or seconds <= 0 or type(seed) is not int or not 0 <= seed < 2**64:
        raise ValueError('finite positive per-engine budget and uint64 seed required')
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    frozen = output/'frozen'
    frozen.mkdir()
    inputs = [Path(__file__), Path(frame.__file__), frame.NATIVE_SOURCE,
              Path(__file__).with_name('large_parity_map.py'),
              frame.ROOT/'certificates/scalar-lift/hadamard-frame-p919.json',
              frame.ROOT/'certificates/scalar-lift/hadamard-frame-p271.json',
              frame.ROOT/'artifacts/hadamard-7572/t631.json',
              frame.ROOT/'certificates/scalar-lift/echelon-preflight-v2.json']
    for path in inputs:
        shutil.copy2(path, frozen/path.name)
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(frozen.iterdir())}
    write(output/'specification.json', {'schema': 'symmetry-comparison-pilot-v1',
        'per_engine_native_seconds': seconds, 'seed': seed,
        'budget_excludes': ['source validation', 'compilation', 'positive controls', 'rank probes'],
        'source_sha256': hashes, 'platform': platform.platform(),
        'python_version': platform.python_version(),
        'source_capture_phase': 'before compilation and searches'})
    print('Checking exact W19 quotient control.', flush=True)
    control_w = quotient.run(19, 6, output/'W19-control', mode='enumerate', seconds=20, seed=seed)
    if not control_w['chart_exhausted'] or control_w['verified_sources'] != 2:
        raise ArithmeticError('W19 quotient control failed')

    compiler = shutil.which('c++')
    if compiler is None:
        raise RuntimeError('C++17 compiler required')
    binary = frozen/'T-engine'
    subprocess.run([compiler, '-O3', '-std=c++17', str(frozen/'hadamard_frame_search.cpp'),
                    '-o', str(binary)], check=True)
    control_dir = output/'T-controls'
    control_dir.mkdir()
    print('Checking literal T19, planted T631 and independent T271 controls.', flush=True)
    control_t = frame.self_test(control_dir, binary)
    config = json.loads((frozen/'hadamard-frame-p919.json').read_text())
    data = frame.chart(config['p'], config['m'], config['mu'])
    audit = frame.validate_parity_map(data, config)
    ranks = rank_probe(config, seed=seed)
    write(output/'T919-affine-ranks.json', ranks)
    print('T919 affine ranks:', ranks['free_sign_bits_histogram'], flush=True)

    # Equal single-worker native time budgets, sequentially to avoid contention.
    coefficient_file = output/'W919-coefficients.json'
    write(coefficient_file, symmetry.coefficient_record(symmetry.chart(919, 54, 'C3')))
    print('Running the original W919 sampler.', flush=True)
    args = argparse.Namespace(coefficients=coefficient_file, output=output/'W919-baseline',
        mode='random', seconds=seconds, seed=seed, max_patterns=0, max_witnesses=1,
        temperature=1000, minimum_temperature=1, epoch_steps=10000, nice=0)
    directory, command, resume, fingerprint = native.prepare(args)
    write(directory/'launch.json', {'command': command, 'resume_command': resume, 'fingerprint': fingerprint})
    subprocess.run(command, check=True)
    baseline = json.loads((directory/'status.json').read_text())
    if (directory/'verified-witness.json').exists():
        witness = json.loads((directory/'verified-witness.json').read_text())
        baseline['independent_verification'] = symmetry.verify_source(
            witness['rows'], symmetry.chart(919, 54, 'C3'))
    print('Running W919 with packed forced signs and the exact quotient.', flush=True)
    dense = quotient.run(919, 54, output/'W919-quotient', seconds=seconds, seed=seed)

    print('Running T919 with the verified parity map and exact sign filters.', flush=True)
    t_dir = output/'T919'
    t_dir.mkdir()
    table, columns, result = t_dir/'tables.bin', t_dir/'columns.bin', t_dir/'result.json'
    frame.write_tables(table, data, config['head_net'], config['tail_net'])
    frame.write_parity_map(columns, config)
    command = [str(binary), 'search', str(table), str(columns), str(result), str(seconds), str(seed)]
    write(t_dir/'command.json', command)
    subprocess.run(command, check=True)
    t = json.loads(result.read_text())
    t_proof = frame.verify_endpoint(t['states'], data, t_dir/'verified') if 'states' in t else None
    # Also bind the executable generated from the captured C++ source.
    hashes['T-engine'] = hashlib.sha256(binary.read_bytes()).hexdigest()
    for original in inputs:
        if hashlib.sha256(original.read_bytes()).hexdigest() != hashes[original.name]:
            raise RuntimeError('input changed during pilot: ' + str(original))
    summary = {'schema': 'symmetry-comparison-pilot-v1', 'per_engine_native_seconds': seconds,
        'seed': seed, 'source_sha256': hashes,
        'controls': {'W19': {'complete': control_w['chart_exhausted'],
                            'quotient_sources': control_w['verified_sources']}, 'T': control_t},
        'W919_baseline': baseline, 'W919_quotient': dense,
        'T919': {'parity_validation': audit, 'search': t, 'endpoint': t_proof,
                 'affine_rank_probe': {k: v for k, v in ranks.items() if k != 'patterns'}},
        'rates': {
            'W919_original_raw_words_per_second': baseline['totals']['axis_patterns_evaluated']/baseline['elapsed_seconds'],
            'W919_gauge_box_words_per_second': dense['axis_words_visited']/dense['seconds'],
            'T919_axis_lifts_per_second': t['axis_patterns_sign_lifted']/t['seconds']},
        'scope': 'Bounded construction pilots. Raw words, gauge-box words and sign lifts are different work units.',
        'search_complete': False, 'new_order_claimed': False,
        'T919_source_found': 'states' in t,
        'W919_source_found': bool(dense['verified_sources'] or baseline['totals']['verified_witnesses'])}
    write(output/'summary.json', summary)
    print(json.dumps({'rates': summary['rates'], 'W919_source_found': summary['W919_source_found'],
                      'T919_source_found': summary['T919_source_found'], 'output': str(output)}, indent=2))
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=30)
    parser.add_argument('--seed', type=int, default=20261127)
    args = parser.parse_args(argv)
    run(args.output, seconds=args.seconds, seed=args.seed)


if __name__ == '__main__':
    main()
