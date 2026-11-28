"""Versioned selection retaining every admissible chart and one endpoint ledger.

This is a bounded necessary-condition audit, not a matrix search. The v1
modules and certificates remain historical replays. No largest-multiplier
pruning is used here, and knownness tests are identical for both source types.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from sympy import divisors, isprime

from . import echelon_frontier as frontier
from .echelon_multiplier_scan import arithmetic_charts, known_t_lengths, knownness_provenance
from .williamson_symmetry import identity_row_types, c3_row_types

ROOT = Path(__file__).resolve().parents[2]
CERTIFICATE = Path('certificates/scalar-lift/echelon-preflight-v2.json')


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def dense_charts(primes, max_orbits=80):
    """All passing identity/C3 charts for the declared primes and orbit bound."""
    if type(max_orbits) is not int or max_orbits < 1:
        raise ValueError('positive integer orbit bound required')
    result = []
    for p in sorted(set(primes)):
        if type(p) is not int or p <= 2 or not isprime(p):
            raise ValueError('odd prime source lengths required')
        for mm in divisors(p - 1):
            m = int(mm)
            n = (p - 1) // m
            if m % 2 or n > max_orbits:
                continue
            for action, fn in [('identity', identity_row_types), ('C3', c3_row_types)]:
                if action == 'C3' and m % 6:
                    continue
                rows = fn(p, m, n)
                if rows:
                    result.append({'p': p, 'm': m, 'coordinate_action': action,
                                   'nonzero_orbits': n, 'necessary_DC_rows': rows})
    return sorted(result, key=lambda r: (r['p'], r['nonzero_orbits'], r['coordinate_action']))


def positive_orders(base, widths, ceiling):
    """Same sufficient construction gates and bounded product closure for all routes."""
    known = dict(base)
    lengths = sorted(t for t in known_t_lengths(ceiling // 4) if t <= ceiling // 4)
    powers = frontier.prime_powers(ceiling // 2)
    wt = set(widths) | {193, 241, 397, 433, 761, 883}
    miyamoto = {269, 509, 613, 809}
    for s in range(1, ceiling // 4 + 1):
        if s in wt:
            kind = 'known-T-times-Williamson-type'
        elif s in miyamoto:
            kind = 'known-T-times-commuting-Miyamoto-blocks'
        elif (2*s - 1) % 4 == 1 and 2*s - 1 in powers:
            kind = 'known-T-times-Turyn-Williamson'
        else:
            continue
        for t in lengths:
            n = 4*s*t
            if n > ceiling:
                break
            known.setdefault(n, {'construction': kind, 't': t, 's': s})
    # Apply closure after all positive seeds, including the additional gates.
    for n in range(4, ceiling + 1, 4):
        if n not in known:
            for aa in divisors(n):
                a = int(aa)
                if a <= 1 or a*a > n:
                    continue
                if a in known and n//a in known:
                    known[n] = {'construction': 'Kronecker', 'factors': [a, n//a]}
                    break
    return known


def endpoint_routes(p, partners, ceiling):
    """Every product with the retained partners, including H2 descendants."""
    result = {}
    for partner in partners:
        n, exponent = 4*p*partner['size'], 0
        while n <= ceiling:
            route = {'partner': partner['id'], 'partner_size': partner['size'],
                     'base_order': 4*p*partner['size'], 'tensor_H2_exponent': exponent}
            result.setdefault(n, []).append(route)
            n *= 2
            exponent += 1
    return result


def build_report(root=ROOT, *, t_orbits=74, williamson_orbits=80, ceiling=100000):
    root = Path(root)
    inputs = {}

    def load(name):
        raw = (root / name).read_bytes()
        inputs[str(name)] = hashlib.sha256(raw).hexdigest()
        return json.loads(raw)

    f = frontier.build_report(root, ceiling, include_candidate_pool=True)
    inputs.update(f['input_sha256'])
    ledger = load(frontier.COMPLETED)
    base = frontier.positive_known_orders(
        f['tiers'][0]['current_explorer_gaps'],
        ledger['completed_new_real_orders'] + ledger['completed_known_real_orders'], ceiling)
    partners = {'T': [], 'Williamson': []}
    widths = set()
    for name, key, kind in [('williamson_inputs.json', 'order', 'Williamson'),
                            ('near_williamson_inputs.json', 'width', 'near-Williamson')]:
        path = 'experiments/scalar_lift/' + name
        for row in load(path)['entries']:
            size = row[key]
            widths.add(size)
            partners['T'].append({'id': f'{kind}:{size}', 'size': size,
                                  'input': path, 'entry_key': {key: size},
                                  'construction': 'T-input substitution in the four-variable design'})
    # These are complete retained source palettes, not arbitrary BH(n,6).
    path = 'artifacts/hadamard-7572/certificate.json'
    load(path)
    partners['T'].append({'id': 'unreal-sixth:3', 'size': 3, 'input': path,
                          'construction': 'verified T-derived sixth-root frame'})
    path = 'certificates/scalar-lift/hadamard-7572-frame-reuse.json'
    for row in load(path)['outputs']:
        size = row['source_order']
        partners['T'].append({'id': f'unreal-sixth:{size}', 'size': size, 'input': path,
                              'entry_key': {'source_order': size},
                              'construction': 'verified T-derived sixth-root frame'})
    path = 'certificates/scalar-lift/tripled-unreal-scalar-endpoints.json'
    for row in load(path)['complete_endpoint_recipes']:
        size = row['source_gram_scale']
        partners['T'].append({'id': f'unreal-sixth:{size}', 'size': size, 'input': path,
                              'entry_key': {'source_gram_scale': size},
                              'construction': 'verified T-derived sixth-root frame'})
    path = 'certificates/scalar-lift/williamson-symmetry-controls.json'
    for row in load(path)['known_T_inputs']:
        partners['Williamson'].append({'id': f'T:{row["t"]}', 'size': row['t'],
                                       'input': path, 'entry_key': {'t': row['t']},
                                       'construction': 'four-variable design substitution'})
    for size in (127, 271, 547, 631):
        path = ('artifacts/hadamard-7572/certificate.json' if size == 631 else
                f'certificates/scalar-lift/hadamard-frame-p{size}.json')
        load(path)
        partners['Williamson'].append({'id': f'T:{size}', 'size': size, 'input': path,
                                       'construction': 'four-variable design substitution'})
    for kind in partners:
        partners[kind].sort(key=lambda r: (r['size'], r['id']))
        if len({r['id'] for r in partners[kind]}) != len(partners[kind]):
            raise ValueError('duplicate source partner identity')

    known = positive_orders(base, widths, ceiling)
    candidates = set(range(4, ceiling + 1, 4)) - known.keys()
    status = {n: frontier.candidate_status(n, f) for n in sorted(candidates)}
    t_charts = arithmetic_charts(t_orbits)
    # All prime factors reachable from a candidate by a retained T partner,
    # including its H2 descendants. No source with an eligible route is lost.
    primes = set()
    for n in candidates:
        for partner in partners['Williamson']:
            if n % (4*partner['size']):
                continue
            p = n // (4*partner['size'])
            while p % 2 == 0:
                p //= 2
            if p > 2 and isprime(p):
                primes.add(p)
    w_charts = dense_charts(primes, williamson_orbits)
    sources, endpoints = [], {}
    excluded = []
    for kind, charts in [('T', t_charts), ('Williamson', w_charts)]:
        for p in sorted({r['p'] for r in charts}):
            routes = endpoint_routes(p, partners[kind], ceiling)
            useful = sorted(set(routes) & candidates)
            selected = [dict(r) for r in charts if r['p'] == p]
            if not useful:
                excluded.extend({'kind': kind, **r} for r in selected)
                continue
            source_id = f'{kind}:{p}'
            for row in selected:
                row['id'] = f'{source_id}:m{row["m"]}:{row["coordinate_action"]}'
                row['unfiltered_axis_bits'] = 2*row['nonzero_orbits']
                row['fixed_axis_sign_dimension'] = 0 if kind == 'Williamson' else None
                row['feasibility'] = 'necessary_conditions_only'
                row['other_admissible_charts'] = [
                    {'m': other['m'], 'coordinate_action': other['coordinate_action'],
                     'nonzero_orbits': other['nonzero_orbits']}
                    for other in selected if (other['m'], other['coordinate_action']) !=
                    (row['m'], row['coordinate_action'])]
            counts = dict(sorted(Counter(status[n] for n in useful).items()))
            sources.append({'id': source_id, 'kind': kind, 'p': p, 'charts': selected,
                            'candidate_orders': useful, 'candidate_counts_by_evidence': counts,
                            'all_compatible_orders': sorted(routes)})
            for n, recipes in sorted(routes.items()):
                endpoint = endpoints.setdefault(n, {'order': n,
                    'status': 'known_construction' if n in known else status[n],
                    'positive_recipe': known.get(n), 'routes': []})
                endpoint['routes'].extend({'missing_source': source_id, **r} for r in recipes)
    code = ['experiments/scalar_lift/echelon_preflight.py',
            'experiments/scalar_lift/echelon_multiplier_scan.py',
            'experiments/scalar_lift/echelon_frontier.py',
            'experiments/scalar_lift/williamson_symmetry.py']
    for name in code:
        inputs[name] = hashlib.sha256((root/name).read_bytes()).hexdigest()
    return {'schema': 'symmetry-source-preflight-v2',
            'scope': 'Bounded prime-length identity/C3 necessary screens and conditional endpoint routes.',
            'bounds': {'T_nonzero_orbits': t_orbits, 'Williamson_nonzero_orbits': williamson_orbits,
                       'endpoint_order_inclusive': ceiling},
            'all_admissible_charts_retained_for_eligible_sources': True,
            'largest_multiplier_pruning': False,
            'coordinate_action_generators': 'canonical residue generators; conjugate C3 orientations identified',
            'partners': partners, 'sources': sources,
            'endpoint_ledger': [endpoints[n] for n in sorted(endpoints)],
            'arithmetic_chart_counts': {'T': len(t_charts), 'Williamson': len(w_charts)},
            'charts_without_candidate_endpoints_count': len(excluded),
            'charts_without_candidate_endpoints_sha256': digest(excluded),
            'positive_recipe_count': len(known),
            'positive_recipes_sha256': digest([[n, known[n]] for n in sorted(known)]),
            'positive_gate_provenance': knownness_provenance(),
            'frontier_provenance': f['primary_records'], 'input_sha256': inputs,
            'interpretation': {'matrix_search_performed': False, 'new_orders_claimed': False,
                'unassessed_candidates_are_known_gaps': False,
                'chart_absence_proves_nonexistence': False,
                'source_ranking': 'No runtime or hit-probability ranking inferred from orbit count.'}}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--t-orbits', type=int, default=74)
    parser.add_argument('--williamson-orbits', type=int, default=80)
    parser.add_argument('--ceiling', type=int, default=100000)
    args = parser.parse_args(argv)
    report = build_report(t_orbits=args.t_orbits, williamson_orbits=args.williamson_orbits,
                          ceiling=args.ceiling)
    target = args.output or ROOT/CERTIFICATE
    if args.check:
        if json.loads(target.read_text()) != report:
            raise SystemExit('preflight certificate differs')
    elif args.output:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'sources': len(report['sources']),
        'retained_charts': sum(len(r['charts']) for r in report['sources']),
        'unique_candidate_orders': len({n for r in report['sources'] for n in r['candidate_orders']}),
        'endpoint_ledger_orders': len(report['endpoint_ledger'])}, indent=2))


if __name__ == '__main__':
    main()
