#!/usr/bin/env python3
"""Portable exact unsigned-parity census of four finite C3 T-input strata.

Uses only the Python standard library and p,m,mu,head_net,tail_net from
archived configs. No project modules, field maps, compressed tables, NumPy,
native executable, or retained census output is imported or trusted.

At position x, one channel has value +/-1. Modulo two, its sign disappears,
so a nonzero unsigned summed support-intersection parity at any cyclic
shift excludes every choice of signs. We exhaust the declared axis boxes.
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


CASES = (('T919', (33, 31)), ('T1453', (42,)), ('T1951', (49,)))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prime_divisors(n):
    divisors = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            divisors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        divisors.append(n)
    return divisors


def literal_orbits_and_shifts(p, m, mu):
    require(p > 3 and all(p % d for d in range(2, math.isqrt(p)+1)), 'p must be prime >3')
    require(m > 0 and m % 3 == 0 and m % 2 == 1 and (p-1) % m == 0, 'invalid odd C3 multiplier order')
    require(0 < mu < p and pow(mu, m, p) == 1, 'invalid multiplier')
    require(all(pow(mu, m//q, p) != 1 for q in prime_divisors(m)), 'multiplier order is not m')
    seen = {0}
    orbits, orbit_masks, tail_masks = [], [], []
    for x in range(1, p):
        if x in seen:
            continue
        orbit = []
        phase_masks = [0, 0, 0]
        y = x
        for k in range(m):
            require(y not in seen, 'multiplier orbit overlaps')
            seen.add(y)
            orbit.append(y)
            phase_masks[k % 3] |= 1 << y
            y = y*mu % p
        require(y == x, 'multiplier orbit failed to close')
        orbits.append(orbit)
        orbit_masks.append(phase_masks[0] | phase_masks[1] | phase_masks[2])
        # Base color a=0,1,2 means actual coordinate a+1 at the orbit representative.
        # Multiplication by mu advances that coordinate by the positive C3 cycle.
        tail_masks.append(tuple(tuple(phase_masks[(j-a) % 3] for j in range(3)) for a in range(3)))
    require(len(seen) == p and orbits[0][0] == 1, 'incomplete residue partition')
    require(len(orbits)*m == p-1, 'wrong nonzero orbit count')

    # C(mu*s)=C(s) because mu permutes the three tail channels; C(-s)=C(s).
    # Derive all shift classes directly in the residue group, independently of
    # source maps and all compressed coefficient tables.
    shift_seen = {0}
    shifts, class_sizes = [], []
    for s in range(1, p):
        if s in shift_seen:
            continue
        block = set()
        y = s
        for _ in range(m):
            block.update((y, (-y) % p))
            y = y*mu % p
        require(y == s and len(block) == 2*m, 'wrong signed multiplier shift class')
        require(not (block & shift_seen), 'overlapping shift classes')
        shift_seen.update(block)
        shifts.append(s)
        class_sizes.append(len(block))
    require(len(shift_seen) == p and len(shifts)*2*m == p-1, 'incomplete nonzero shift partition')
    return orbits, orbit_masks, tail_masks, shifts, class_sizes


def correlation_parity(supports, shift, p, full):
    parity = 0
    for support in supports:
        rotated = ((support >> shift) | (support << (p-shift))) & full
        parity ^= (support & rotated).bit_count() & 1
    return parity


def census(case, heads, bundle):
    started = time.monotonic()
    config_path = bundle / case / 'config.json'
    config = json.loads(config_path.read_text())
    p, m, mu = (config[k] for k in ('p', 'm', 'mu'))
    require(all(type(x) is int for x in (p,m,mu)), 'p,m,mu must be exact integers')
    head_net, tail_net = (config[k] for k in ('head_net','tail_net'))
    require(type(head_net) is int and type(tail_net) is int, 'DC counts must be integers')
    require((1+m*head_net)**2 + 3*(m//3*tail_net)**2 == p, 'DC norm fails')
    orbits, orbit_masks, tail_masks, shifts, class_sizes = literal_orbits_and_shifts(p,m,mu)
    N = len(orbits)
    full = (1 << p)-1
    reports = []
    for H in heads:
        stratum_started = time.monotonic()
        require(0 < H <= N and H >= abs(head_net) and (H-head_net) % 2 == 0, 'invalid head count')
        t = N-H
        require(t >= abs(tail_net) and (t-tail_net) % 2 == 0, 'invalid tail count')
        expected = math.comb(N-1,t) * 3**t
        words = 0
        survivors = []
        rejects = [0]*len(shifts)
        # Orbit0 is represented by residue1 and fixed to the head. For H>0,
        # multiplicative residue reindexing places any head there while
        # preserving C3 covariance. The origin is also on the head.
        for positions in itertools.combinations(range(1,N), t):
            tail_union = 0
            for j in positions:
                tail_union |= orbit_masks[j]
            head = full ^ tail_union
            require(head.bit_count() == 1+m*H, 'wrong head support cardinality')
            for colors in itertools.product(range(3), repeat=t):
                tails = [0,0,0]
                for j,a in zip(positions,colors):
                    masks = tail_masks[j][a]
                    for k in range(3):
                        tails[k] |= masks[k]
                supports = (head, *tails)
                require(sum(mask.bit_count() for mask in supports) == p, 'wrong total support size')
                require((head | tails[0] | tails[1] | tails[2]) == full, 'incomplete supports')
                words += 1
                for ell,s in enumerate(shifts):
                    if correlation_parity(supports,s,p,full):
                        rejects[ell] += 1
                        break
                else:
                    # No signs are enumerated. Nonempty parity survivors would
                    # leave this stratum unresolved, and are reported literally.
                    survivors.append({'tail_orbit_representatives':[orbits[j][0] for j in positions], 'tail_base_axes':[a+1 for a in colors]})
        require(words == expected and sum(rejects)+len(survivors) == words, 'incomplete word census')
        reports.append({'head_count':H,'tail_count':t,'expected_axis_words':expected,'axis_words_exhausted':words,'parity_survivors':len(survivors),'survivors':survivors,'first_odd_shift_rejection_counts':dict(zip(map(str,shifts),rejects)),'seconds':time.monotonic()-stratum_started})
    return {'case':case,'p':p,'m':m,'mu':mu,'head_net':head_net,'tail_net':tail_net,'nonzero_orbits':N,'orbit_representatives':[orb[0] for orb in orbits],'shift_representatives':shifts,'shift_class_sizes':class_sizes,'config_relative_path':str(config_path.relative_to(bundle)),'config_sha256':sha256(config_path),'counts':reports,'seconds':time.monotonic()-started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle',type=Path,required=True,help='Archived source-search-failure-audit directory')
    parser.add_argument('--output',type=Path,help='Write JSON here; otherwise print it to stdout')
    args = parser.parse_args()
    started = time.monotonic()
    cases = [census(case,heads,args.bundle) for case,heads in CASES]
    words = sum(row['axis_words_exhausted'] for case in cases for row in case['counts'])
    survivors = sum(row['parity_survivors'] for case in cases for row in case['counts'])
    require(words == 155685,'wrong four-stratum cardinality')
    result = {'schema':'literal-unsigned-extreme-head-census-v1','scope':'Complete necessary unsigned correlation-parity census of the four declared first-head-gauge C3 charts. Sign-independent empty sets exclude only these head strata; they do not exclude other strata, other symmetry charts, arbitrary T-inputs or Hadamard matrices.','method':'Literal residue-orbit support bitmaps and cyclic intersections; no project modules, binary field/parity maps, compressed tables, NumPy or native binary. Every word is rejected at an explicitly counted odd-parity representative shift, or retained as a survivor.','script_sha256':sha256(__file__),'cases':cases,'total_axis_words_exhausted':words,'total_parity_survivors':survivors,'seconds':time.monotonic()-started}
    encoded = json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(encoded)
        print(json.dumps({'output':str(args.output),'total_axis_words_exhausted':words,'total_parity_survivors':survivors,'seconds':result['seconds'],'script_sha256':result['script_sha256']}))
    else:
        sys.stdout.write(encoded)
    return 0 if survivors == 0 else 1


if __name__ == '__main__':
    raise SystemExit(main())
