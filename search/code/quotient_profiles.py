"""Exact necessary compressed-profile catalogues on finite abelian quotients.

Four integer rows c on Q satisfy sum_i PAF(c_i)(0)=4s+4d and
sum_i PAF(c_i)(t)=4s for t!=0. Entries have parity s and absolute value
at most s, as required of sums of s signs. Here d (``defect'') defaults
to |Q|-1, but MUST stay unchanged under further quotient projection.

The catalogue is complete modulo independent row translations in Q,
independent row negations, and row permutations. It does not quotient
individual row reversals or additional common automorphisms. It is not a
classification of binary lifts, Hadamard matrices, or Hadamard equivalence.
No unconditional matrix existence follows from a retained profile.

Completeness: set x=(c-(s mod2))/2. Then sum_i D(x_i)=d(|Q|-1),
D(x)=|Q| sum x^2-(sum x)^2, and D(x)>=|Q|(max x-min x)^2/2.
Every relative row can therefore be enumerated in a fixed finite alphabet.
All parity-compatible baselines are restored within rigorous energy and
entry bounds. A two-pair signature join imposes every correlation equation.
Every emitted profile receives an independent literal integer replay.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
from itertools import combinations_with_replacement, product
import json
from math import isqrt, prod
from pathlib import Path
from time import perf_counter
from typing import Iterable, Sequence

Row = tuple[int, ...]
Profile = tuple[Row, Row, Row, Row]
MAX_QUOTIENT_POINTS = 64


@lru_cache(maxsize=None)
def group_data(moduli: tuple[int, ...]):
    if not moduli or any(not isinstance(n, int) or n < 1 for n in moduli):
        raise ValueError("moduli must be a nonempty tuple of positive integers")
    if prod(moduli) > MAX_QUOTIENT_POINTS:
        raise ValueError(f"quotient cardinality exceeds implementation cap {MAX_QUOTIENT_POINTS}")
    points = tuple(product(*(range(n) for n in moduli)))
    index = {g: i for i, g in enumerate(points)}
    translations = tuple(tuple(index[tuple((x+y) % n for x,y,n in zip(g,t,moduli))]
                               for g in points) for t in points)
    inversions = tuple(tuple(index[tuple((a-x) % n for a,x,n in zip(t,g,moduli))]
                             for g in points) for t in points)
    vertex_reflections = tuple(tuple(index[tuple((2*a-x) % n for a,x,n in zip(t,g,moduli))]
                                    for g in points) for t in points)
    return points, translations, inversions, vertex_reflections


def canonical_row(row: Sequence[int], moduli: tuple[int, ...] = (6,)) -> Row:
    row = tuple(row)
    _, translations, _, _ = group_data(tuple(moduli))
    if len(row) != len(translations):
        raise ValueError("row length differs from quotient cardinality")
    return min(tuple(sign*row[i] for i in p)
               for p in translations for sign in (-1, 1))


def canonical_profile(rows: Sequence[Sequence[int]], moduli: tuple[int, ...] = (6,)) -> Profile:
    if len(rows) != 4:
        raise ValueError("exactly four rows are required")
    return tuple(sorted(canonical_row(r, tuple(moduli)) for r in rows))


def correlation(row: Sequence[int], moduli: tuple[int, ...] = (6,)) -> Row:
    row = tuple(row)
    _, translations, _, _ = group_data(tuple(moduli))
    if len(row) != len(translations):
        raise ValueError("row length differs from quotient cardinality")
    return tuple(sum(row[i]*row[j] for i,j in enumerate(p)) for p in translations)


def row_variance(row: Sequence[int]) -> int:
    """Variance of x=(c-e)/2, with the constant e cancelling exactly."""
    if not row or any(not isinstance(v,int) or (v-row[0]) % 2 for v in row):
        raise ValueError("a nonempty row of uniform parity is required")
    numerator = len(row)*sum(v*v for v in row)-sum(row)**2
    if numerator % 4:
        raise ValueError("row entries do not have uniform parity")
    return numerator//4


def has_vertex_reflection(row: Sequence[int], moduli: tuple[int, ...] = (6,)) -> bool:
    """Some translated origin makes the row invariant under g -> -g."""
    row = tuple(row)
    return any(all(row[i] == row[j] for i,j in enumerate(p))
               for p in group_data(tuple(moduli))[3])


def has_any_reflection(row: Sequence[int], moduli: tuple[int, ...] = (6,)) -> bool:
    """Invariant under g -> a-g for some a, including nonvertex axes."""
    row = tuple(row)
    return any(all(row[i] == row[j] for i,j in enumerate(p))
               for p in group_data(tuple(moduli))[2])


def signed_orbit_sums(weights: Iterable[int]) -> frozenset[int]:
    """All literal sums of +/- orbit lengths; no independence beyond a fibre."""
    values = {0}
    for weight in weights:
        if not isinstance(weight, int) or weight < 1:
            raise ValueError("orbit weights must be positive integers")
        values = {v+sign*weight for v in values for sign in (-1, 1)}
    return frozenset(values)


def validate_profile(rows: Sequence[Sequence[int]], s: int,
                     moduli: tuple[int, ...] = (6,), defect: int | None = None) -> bool:
    """Check bounds, parity and ALL quotient shifts directly from literal rows."""
    q = prod(moduli)
    defect = q-1 if defect is None else defect
    if not isinstance(s,int) or s < 1 or not isinstance(defect,int) or defect < 0:
        return False
    try:
        group_data(tuple(moduli))
    except ValueError:
        return False
    if len(rows) != 4 or any(len(r) != q for r in rows):
        return False
    if any(not isinstance(v, int) or abs(v) > s or (v-s) % 2
           for r in rows for v in r):
        return False
    # This replay intentionally does not use the join signatures.
    points = tuple(product(*(range(n) for n in moduli)))
    index = {g: i for i,g in enumerate(points)}
    values = []
    for shift in points:
        total = 0
        for r in rows:
            for i,g in enumerate(points):
                h = tuple((a+b) % n for a,b,n in zip(g,shift,moduli))
                total += r[i]*r[index[h]]
        values.append(total)
    return values == [4*s+4*defect]+[4*s]*(q-1)


def project_profile(rows: Sequence[Sequence[int]], moduli: tuple[int, ...],
                    quotient_moduli: tuple[int, ...]) -> Profile:
    """Sum over fibres of coordinatewise reduction; retain the SAME defect."""
    moduli, quotient_moduli = tuple(moduli), tuple(quotient_moduli)
    group_data(moduli)
    group_data(quotient_moduli)
    if len(moduli) != len(quotient_moduli) or any(a % b for a,b in zip(moduli, quotient_moduli)):
        raise ValueError("quotient moduli must divide corresponding domain moduli")
    source = group_data(moduli)[0]
    dest = group_data(quotient_moduli)[0]
    dest_index = {g: i for i,g in enumerate(dest)}
    if len(rows) != 4 or any(len(r) != len(source) for r in rows):
        raise ValueError("exactly four rows of the source cardinality are required")
    answer = []
    for row in rows:
        projected = [0]*len(dest)
        for g,value in zip(source,row):
            projected[dest_index[tuple(a % n for a,n in zip(g,quotient_moduli))]] += value
        answer.append(tuple(projected))
    return tuple(answer)


@lru_cache(maxsize=None)
def _relative_rows(moduli: tuple[int, ...], defect: int, max_relative_words: int):
    q = prod(moduli)
    budget = defect*(q-1)
    height = isqrt((2*budget)//q)
    work = 1
    for _ in range(q):
        work *= height+1
        if work > max_relative_words:
            raise ValueError(f"relative enumeration exceeds cap {max_relative_words} "
                             f"({height+1} values in each of {q} positions)")
    translations = group_data(moduli)[1]
    shapes = set()
    possible_D = set()
    for row in product(range(height+1), repeat=q):
        if min(row) != 0:
            continue
        D = q*sum(x*x for x in row)-sum(row)**2
        if D > budget:
            continue
        if any(sum((row[i]-row[j])**2 for i,j in enumerate(p)) > 2*defect
               for p in translations[1:]):
            continue
        shape = min(tuple(row[i] for i in p) for p in translations)
        shapes.add(shape)
        possible_D.add(D)
    variance_patterns = tuple(v for v in combinations_with_replacement(sorted(possible_D),4)
                              if sum(v) == budget)
    usable_D = {v for pattern in variance_patterns for v in pattern}
    shapes = tuple(sorted(row for row in shapes
                          if q*sum(x*x for x in row)-sum(row)**2 in usable_D))
    return shapes, variance_patterns, height, work


def build_catalogue(s: int, moduli: tuple[int, ...] = (6,), defect: int | None = None,
                    orbit_weights: Sequence[int] | None = None,
                    max_relative_words: int = 1_000_000,
                    max_row_pairs: int = 5_000_000,
                    max_profiles: int = 100_000) -> dict:
    """Return every canonical compressed profile in the declared finite model."""
    start = perf_counter()
    moduli = tuple(moduli)
    group_data(moduli)
    q = prod(moduli)
    if not isinstance(s, int) or s < 1:
        raise ValueError("fibre size s must be a positive integer")
    defect = q-1 if defect is None else defect
    if not isinstance(defect, int) or defect < 0:
        raise ValueError("defect must be a nonnegative integer")
    if any(not isinstance(cap,int) or cap < 1
           for cap in (max_relative_words,max_row_pairs,max_profiles)):
        raise ValueError("all computational caps must be positive integers")
    allowed = None
    if orbit_weights is not None:
        orbit_weights = tuple(orbit_weights)
        if sum(orbit_weights) != s:
            raise ValueError("orbit weights must sum to fibre size s")
        allowed = signed_orbit_sums(orbit_weights)
    shapes, variance_patterns, height, raw_relative_words = _relative_rows(
        moduli, defect, max_relative_words)
    target_energy = 4*s+4*defect
    minimum_entry = s % 2 if allowed is None else min(map(abs, allowed))
    minimum_row_energy = q*minimum_entry**2
    max_energy = target_energy-3*minimum_row_energy
    row_count_cap = (isqrt(8*max_row_pairs+1)-1)//2
    rows = set()
    if max_energy >= 0:
        bound = min(s, isqrt(max_energy))
        for shape in shapes:
            for baseline in range(-bound, bound+1):
                if (baseline-s) % 2:
                    continue
                row = tuple(baseline+2*x for x in shape)
                if max(row) > bound or sum(x*x for x in row) > max_energy:
                    continue
                if allowed is not None and any(x not in allowed for x in row):
                    continue
                rows.add(canonical_row(row, moduli))
                if len(rows) > row_count_cap:
                    raise ValueError(f"row join exceeds cap {max_row_pairs} pairs")
    rows = tuple(sorted(rows))
    all_pairs = len(rows)*(len(rows)+1)//2
    if all_pairs > max_row_pairs:
        raise ValueError(f"row join needs up to {all_pairs} pairs, exceeds cap {max_row_pairs}")
    signatures = []
    for row in rows:
        corr = correlation(row, moduli)
        signatures.append((corr[0],)+tuple(corr[0]-v for v in corr[1:]))
    buckets = defaultdict(list)
    retained_pairs = 0
    for i,left in enumerate(signatures):
        for j in range(i,len(rows)):
            key = tuple(a+b for a,b in zip(left,signatures[j]))
            if key[0] > target_energy-2*minimum_row_energy:
                continue
            if any(v > 4*defect for v in key[1:]):
                continue
            buckets[key].append((i,j))
            retained_pairs += 1
    target = (target_energy,)+(4*defect,)*(q-1)
    profiles = []
    for key,pairs in sorted(buckets.items()):
        needed = tuple(t-v for t,v in zip(target,key))
        for i,j in pairs:
            for k,l in buckets.get(needed,()):
                if j <= k:
                    profile = (rows[i],rows[j],rows[k],rows[l])
                    if not validate_profile(profile,s,moduli,defect):
                        raise ArithmeticError("literal all-shift replay rejected a joined profile")
                    if len(profiles) >= max_profiles:
                        raise ValueError(f"profile count exceeds cap {max_profiles}")
                    profiles.append(profile)
    profiles.sort()
    if len(profiles) != len(set(profiles)):
        raise ArithmeticError("duplicate canonical profile")
    records = [dict(rows=p, variance_multiset=sorted(row_variance(r) for r in p),
                    row_sums=[sum(r) for r in p],
                    vertex_reflective_rows=[has_vertex_reflection(r,moduli) for r in p],
                    any_reflective_rows=[has_any_reflection(r,moduli) for r in p]) for p in profiles]
    variance_counts = Counter(tuple(r['variance_multiset']) for r in records)
    payload = dict(quotient_moduli=moduli,fibre_size=s,defect=defect,
                   orbit_weights=orbit_weights,profiles=profiles)
    digest = hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return dict(schema="exact-four-row-quotient-profiles-v1", quotient_moduli=moduli,
        quotient_order=q, fibre_size=s, defect=defect,
        target_combined_correlations=[target_energy]+[4*s]*(q-1),
        target_squared_row_sum_total=4*q*s+4*defect,
        alphabet=dict(parity=s % 2,absolute_bound=s,orbit_weights=orbit_weights,
                      allowed_fibre_sums=sorted(allowed) if allowed is not None else None),
        equivalence="independent quotient translations, independent row negations, row permutations",
        additional_domain_automorphisms_quotiented=False,
        canonical_profile_payload_sha256=digest,
        catalogue_complete=True, all_shifts_replayed=True,
        binary_lifts_enumerated=False, hadamard_existence_claimed=False,
        variance_budget=defect*(q-1), relative_row_range_bound=height,
        necessary_variance_patterns=variance_patterns,
        statistics=dict(raw_relative_box_words=raw_relative_words,relative_shapes=len(shapes),
                        canonical_rows=len(rows),retained_row_pairs=retained_pairs,
                        pair_signature_buckets=len(buckets),profiles=len(profiles),
                        all_rows_vertex_reflective=sum(all(r['vertex_reflective_rows']) for r in records),
                        all_rows_some_reflective=sum(all(r['any_reflective_rows']) for r in records),
                        variance_pattern_counts=[dict(variances=k,profiles=v) for k,v in sorted(variance_counts.items())],
                        seconds=perf_counter()-start), profiles=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--s',type=int,nargs='+',required=True,help='one or more fibre sizes')
    parser.add_argument('--moduli',default='6',help='comma-separated cyclic factor orders; e.g. 6 or 2,2')
    parser.add_argument('--defect',type=int,help='defaults to quotient order minus one; retain under projection')
    parser.add_argument('--orbit-weights',help='comma-separated sign-orbit lengths in one fibre')
    parser.add_argument('--max-relative-words',type=int,default=1_000_000)
    parser.add_argument('--max-row-pairs',type=int,default=5_000_000)
    parser.add_argument('--max-profiles',type=int,default=100_000)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    try:
        moduli = tuple(map(int,args.moduli.split(',')))
        weights = tuple(map(int,args.orbit_weights.split(','))) if args.orbit_weights else None
        catalogues = [build_catalogue(s,moduli,args.defect,weights,
                                     args.max_relative_words,args.max_row_pairs,args.max_profiles) for s in args.s]
    except (ValueError,ZeroDivisionError) as error:
        parser.error(str(error))
    result = catalogues[0] if len(catalogues)==1 else dict(catalogues=catalogues)
    data = json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(data)
        print(json.dumps(dict(output=str(args.output),catalogues=[dict(fibre_size=r['fibre_size'],
            profiles=r['statistics']['profiles'],seconds=r['statistics']['seconds']) for r in catalogues])))
    else:
        print(data,end='')


if __name__ == '__main__':
    main()
