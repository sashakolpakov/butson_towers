#!/usr/bin/env python3
"""Exact, bounded, sign-independent parity census of rare high-head strata.

No repository edits, source claims, or sign-lift caps. Requires first nonzero
multiplier orbit to be a head; every source in the selected H>0 strata has a
negative head and can be rescaled to this gauge while preserving C3 covariance.
The sign-independent condition is necessary even before fixing that head sign.
"""
from __future__ import annotations
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path('/Users/sasha/butson_towers')
sys.path.insert(0, str(ROOT))
from experiments.scalar_lift import hadamard_frame_search as frame


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def invert_binary(columns):
    n = len(columns)
    rows = [sum(((columns[j] >> i) & 1) << j for j in range(n)) | (1 << (n+i)) for i in range(n)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if (rows[i] >> j) & 1)
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(n):
            if i != j and ((rows[i] >> j) & 1):
                rows[i] ^= rows[j]
    inverse_rows = [row >> n for row in rows]
    inverse_columns = [sum(((row >> j) & 1) << i for i, row in enumerate(inverse_rows)) for j in range(n)]
    assert all(frame.binary_linear(columns, inverse_columns[j]) == 1 << j for j in range(n))
    assert all(frame.binary_linear(inverse_columns, columns[j]) == 1 << j for j in range(n))
    return inverse_columns


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--config', default='certificates/scalar-lift/hadamard-frame-p919.json')
    parser.add_argument('--heads', default='33,31')
    parser.add_argument('--output', default='/tmp/T919-rare-high-head-parity-census-replay.json')
    args = parser.parse_args()
    started = time.monotonic()
    path = ROOT / args.config
    config = json.loads(path.read_text())
    data = frame.chart(config['p'], config['m'], config['mu'])
    validation = frame.validate_parity_map(data=data, config=config)
    d = config['field_degree']
    N = data['n'] - 1
    assert N == 2*d
    assert config['head_net'] == -1 and config['tail_net'] == 1
    inverse = invert_binary(config['inverse_columns'])
    mask = (1 << d) - 1
    axis_spectra = [(0, inverse[2*j], inverse[2*j+1], inverse[2*j] ^ inverse[2*j+1]) for j in range(N)]
    counts, survivors = [], []
    control_count = 0
    for H in map(int, args.heads.split(',')):
        assert 0 < H <= N and H % 2 == 1
        tail_count = N-H
        seen = survived = 0
        # The nonzero orbit represented by residue 1 is the first head.
        # Every other orbit may independently be head0 or tail1/2/3.
        for positions in itertools.combinations(range(1,N), tail_count):
            for axes in itertools.product((1,2,3), repeat=tail_count):
                spectral = 0
                for j, axis in zip(positions, axes):
                    spectral ^= axis_spectra[j][axis]
                P,Q,U,V = [(spectral >> (i*d)) & mask for i in range(4)]
                determinant = (frame.field_multiply(P,V,d,config['field_modulus']) ^ frame.field_multiply(Q,U,d,config['field_modulus']))
                parity_ok = determinant == 1
                seen += 1
                # Literal unsigned all-channel autocorrelation controls are
                # independent of the compressed chart coefficient evaluation.
                # Testing representative shifts is complete by C3 covariance
                # and reversal. Their parity is independent of all signs.
                if seen <= 8:
                    states = [0] * data['n']
                    for j, axis in zip(positions, axes):
                        states[j+1] = 2*axis
                    literal = frame.expand(states,data)
                    residues = [int(np.sum(literal * np.roll(literal,-s,axis=1))) % 2 for s in data['shifts']]
                    assert (not any(residues)) == parity_ok
                    control_count += 1
                if parity_ok:
                    survived += 1
                    survivors.append({'head_count': H, 'tail_positions_zero_based_nonzero_orbits': positions, 'tail_axes': axes})
        expected = math.comb(N-1,tail_count) * 3**tail_count
        assert seen == expected
        counts.append({'head_count':H,'tail_count':tail_count,'axis_words_exhausted':seen,'expected_axis_words':expected,'parity_survivors':survived})
    result = {
        'p':config['p'],'m':config['m'],'mu':config['mu'],'nonzero_orbits':N,
        'head_net':config['head_net'],'tail_net':config['tail_net'],
        'scope':'Complete sign-independent parity census of the listed head strata in this C3 multiplier chart, using origin and first nonzero orbit on head axis0. No integer sign search is needed for empty parity strata. No exclusion of other head strata or multiplier charts.',
        'gauge_completeness':'H is positive and signed head net is -1, so a negative head exists; multiplication of residues sends such a head to the orbit of 1, preserving the subgroup and C3 action. Parity is independent of the negative sign.',
        'map_validation':validation,'inverse_basis_vectors_checked_both_directions':4*d,
        'literal_unsigned_representative_shift_controls':control_count,
        'counts':counts,'survivors':survivors,
        'inputs_sha256':{'script':sha(__file__),'config':sha(path),'parity_and_chart_module':sha(frame.__file__)},
        'input_paths':{'script':str(Path(__file__).resolve()),'config':str(path),'parity_and_chart_module':str(Path(frame.__file__).resolve())},
        'seconds':time.monotonic()-started,
    }
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'output':args.output,'counts':counts,'seconds':result['seconds'],'inputs_sha256':result['inputs_sha256']}))

if __name__ == '__main__':
    main()
