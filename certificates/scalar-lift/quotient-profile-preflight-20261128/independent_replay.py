"""Independent C6 catalogue replay: one forced constant row plus a 2+1 join.

Does not import the production/proposed catalogue tool. Uses literal cyclic
correlation tuples, rather than that tool's two-pair gap signatures.
"""
from collections import defaultdict
from itertools import combinations_with_replacement,product
from math import isqrt
from pathlib import Path
from time import perf_counter
import argparse,hashlib,json

# Independent exhaustive integer-shape proof of the forced C6 constant row.
# D<=25 bounds every pairwise difference by5. No production height formula
# or precomputed variance list is imported here.
possible_D=set()
for z in combinations_with_replacement(range(6),6):
    if z[0]!=0:continue
    D=sum((z[i]-z[j])**2 for i in range(6)for j in range(i))
    if D<=25:possible_D.add(D)
variance_partitions=[v for v in combinations_with_replacement(sorted(possible_D),4)if sum(v)==25]
assert variance_partitions==[(0,0,5,20),(0,0,8,17),(0,5,8,12),(0,8,8,9)]

Q=6
def corr(r):
    return tuple(sum(r[j]*r[(j+t)%Q]for j in range(Q))for t in range(Q))
def canonical(r):
    return min(tuple(e*v for v in r[k:]+r[:k])for k in range(Q)for e in (-1,1))
def catalogue(s,allowed=None):
    target=(4*s+20,)+(4*s,)*5
    maxnorm=target[0]-3*Q*(s%2)**2
    bound=min(s,isqrt(maxnorm))
    rows=set()
    for z in product((0,1,2),repeat=Q):
        if min(z)!=0:continue
        D=sum((z[i]-z[j])**2 for i in range(Q)for j in range(i))
        if D>25:continue
        for b in range(-bound,bound+1):
            if (b-s)%2:continue
            row=tuple(b+2*v for v in z)
            if max(map(abs,row))>bound or sum(v*v for v in row)>maxnorm:continue
            if allowed is not None and any(v not in allowed for v in row):continue
            rows.add(canonical(row))
    rows=sorted(rows);signatures=[corr(r)for r in rows]
    inverse=defaultdict(list)
    for i,key in enumerate(signatures):inverse[key].append(i)
    constants=[r for r in rows if len(set(r))==1]
    result=set()
    for constant in constants:
        cc=corr(constant)
        for i,a in enumerate(signatures):
            for j in range(i,len(rows)):
                b=signatures[j]
                needed=tuple(t-u-v-w for t,u,v,w in zip(target,cc,a,b))
                for k in inverse.get(needed,()):
                    if k<j:continue
                    profile=tuple(sorted((constant,rows[i],rows[j],rows[k])))
                    # Literal full six-shift replay independent of the join.
                    assert tuple(sum(corr(r)[t]for r in profile)for t in range(Q))==target
                    result.add(profile)
    return result

def load_profiles(v):return {tuple(tuple(r)for r in p['rows'])for p in v['profiles']}
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--catalogue',type=Path,required=True)
    parser.add_argument('--weighted',type=Path,required=True)
    args=parser.parse_args()
    expected=json.loads(args.catalogue.read_text())['catalogues']
    records=[]
    for v in expected:
        start=perf_counter();got=catalogue(v['fibre_size'])
        assert got==load_profiles(v)
        records.append(dict(s=v['fibre_size'],profiles=len(got),seconds=perf_counter()-start,
            equals_proposed_catalogue=True))
    weights=(1,8,8,3,24,24,3,24,24)
    allowed={sum(w*e for w,e in zip(weights,ss))for ss in product((-1,1),repeat=len(weights))}
    start=perf_counter();got=catalogue(119,allowed)
    weighted=json.loads(args.weighted.read_text())
    assert got==load_profiles(weighted) and len(got)==4
    def reflective(r):return any(all(r[j]==r[(2*a-j)%6]for j in range(6))for a in range(6))
    assert sum(all(reflective(r)for r in p)for p in got)==2
    def invert_profile(p):return tuple(sorted(canonical((r[0],)+tuple(reversed(r[1:])))for r in p))
    assert {invert_profile(p)for p in got}==got
    orbits={min(p,invert_profile(p))for p in got}
    assert len(orbits)==3
    records.append(dict(s=119,orbit_weights=weights,profiles=len(got),seconds=perf_counter()-start,
        equals_proposed_catalogue=True,all_rows_vertex_reflective=2,
        common_inversion_orbits=3))
    print(json.dumps(dict(success=True,scope='compressed profiles only; no binary lift, border, or Hadamard existence claim',
        method='forced constant row plus full-correlation 2+1 lookup; no catalogue imports',
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records),indent=2))

if __name__=='__main__':
    main()
