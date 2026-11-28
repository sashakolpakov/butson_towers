"""Independent literal mod4 rank replay for the saved bounded T919 sample."""
import json
from pathlib import Path

import numpy as np

from experiments.scalar_lift import hadamard_frame_search as frame
from experiments.scalar_lift.symmetry_pilot import rank_probe


def test_saved_rank_sample_replays_and_matches_literal_correlation_elimination():
    folder = frame.ROOT/'certificates/scalar-lift'
    config = json.loads((folder/'hadamard-frame-p919.json').read_text())
    saved = json.loads((folder/'symmetry-pilot-919-affine-ranks.json').read_text())
    assert rank_probe(config, seed=saved['seed']) == saved
    # Independently reconstruct every residue, then difference the actual
    # integer correlations under each orbit-sign flip. No compressed weights.
    p, mu, m = config['p'], config['mu'], config['m']
    seen, orbits = {0}, [[(0, 0)]]
    for r in range(1, p):
        if r in seen:
            continue
        orbit = [(r*pow(mu, k, p) % p, k % 3) for k in range(m)]
        seen.update(x for x, _ in orbit)
        orbits.append(orbit)
    for record in saved['patterns'][::31]:
        axes, n = record['axes'], len(orbits)
        rows = np.zeros((4, p), dtype=np.int64)
        for a, orbit in zip(axes, orbits):
            for x, phase in orbit:
                rows[0 if a == 0 else 1+(a-1+phase) % 3, x] = 1
        baseline = np.array([np.sum(rows*np.roll(rows, -s, axis=1)) for s in range(1, p)])
        assert np.all(baseline % 2 == 0)
        columns = []
        for orbit in orbits:
            flipped = rows.copy()
            flipped[:, [x for x, _ in orbit]] *= -1
            correlation = np.array([np.sum(flipped*np.roll(flipped, -s, axis=1)) for s in range(1, p)])
            columns.append((correlation-baseline)//2 % 2)
        matrix = np.column_stack(columns + [baseline//2 % 2]).astype(np.uint8)
        extra = np.zeros((4, n+1), dtype=np.uint8)
        extra[0, 0] = extra[1, 1] = extra[1, n] = 1
        for i in range(1, n):
            extra[2 if axes[i] == 0 else 3, i] = 1
        extra[2, n] = (int(extra[2, :n].sum())-config['head_net'])//2 % 2
        extra[3, n] = (int(extra[3, :n].sum())-config['tail_net'])//2 % 2
        matrix = np.vstack((matrix, extra))
        rank = 0
        for col in range(n):
            positions = np.flatnonzero(matrix[rank:, col])
            if not len(positions):
                continue
            at = rank+int(positions[0])
            matrix[[rank, at]] = matrix[[at, rank]]
            for j in range(len(matrix)):
                if j != rank and matrix[j, col]:
                    matrix[j] ^= matrix[rank]
            rank += 1
        assert not np.any((matrix[:, :n].sum(axis=1) == 0) & (matrix[:, n] != 0))
        assert n-rank == record['free_sign_bits'] == 15


def test_pilot_records_bounded_failure_without_existence_or_exhaustion_claims():
    result = json.loads((frame.ROOT/'certificates/scalar-lift/symmetry-pilot-919-v1.json').read_text())
    assert not result['search_complete'] and not result['new_order_claimed']
    assert not result['W919_source_found'] and not result['T919_source_found']
    assert not result['W919_quotient']['chart_exhausted']
    assert result['controls']['W19']['quotient_sources'] == 2
    assert result['controls']['T']['complete_T19_solution_set_size'] == 150
    assert result['controls']['T']['planted_T631_retained']
    assert result['T919']['search']['rank_limit_skipped'] == 0
    assert result['archive']['lossless_member_hash_verification']
