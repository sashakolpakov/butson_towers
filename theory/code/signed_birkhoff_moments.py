"""Exact replay of the rectangle-moment reduction and ideal two-row law.

Only the standard library is used. Local consistency is not a global
sampling theorem, a semidefinite certificate, or new Hadamard existence.
"""
from fractions import Fraction
from itertools import product
from math import comb
import argparse
import json
from pathlib import Path


def parameters(m):
    if m < 2:
        raise ValueError('m must be at least two')
    return 4*m-1, 2*m-1, m-1


def energy_and_rectangles(rows, m):
    v,r,lam=parameters(m)
    if len(rows)!=v or any(len(row)!=v for row in rows):
        raise ValueError('wrong shape')
    if any(x not in (0,1) for row in rows for x in row):
        raise ValueError('not binary')
    if any(sum(row)!=r for row in rows):
        raise ValueError('wrong row margin')
    if any(sum(row[j] for row in rows)!=r for j in range(v)):
        raise ValueError('wrong column margin')
    energy=0; rectangles=0; intersection_sum=0
    for i in range(v):
        for j in range(i+1,v):
            overlap=sum(a*b for a,b in zip(rows[i],rows[j]))
            energy+=2*(overlap-lam)**2
            rectangles+=comb(overlap,2)
            intersection_sum+=2*overlap
    if intersection_sum!=v*(v-1)*lam:
        raise AssertionError('first overlap moment')
    if energy!=4*rectangles-v*(v-1)*lam*(lam-1):
        raise AssertionError('rectangle identity')
    p4=Fraction(4*rectangles,v*v*(v-1)*(v-1))
    p4_ideal=Fraction(lam*(lam-1),v*(v-1))
    if energy!=v*v*(v-1)*(v-1)*(p4-p4_ideal):
        raise AssertionError('orbit fourth moment')
    return {'energy':energy,'rectangles':rectangles,
            'p4':str(p4),'ideal_p4':str(p4_ideal)}


def ideal_two_by_two(m):
    """Exactly normalized law for two columns of the explicit two-row model."""
    v,r,lam=parameters(m)
    counts={(1,1):lam,(1,0):m,(0,1):m,(0,0):m}
    ans={}
    for a,b in product(counts,repeat=2):
        # Entries are in row-major order.
        key=(a[0],b[0],a[1],b[1])
        ans[key]=Fraction(counts[a]*(counts[b]-(a==b)),v*(v-1))
    if sum(ans.values())!=1 or any(p<0 for p in ans.values()):
        raise AssertionError('not a probability law')
    for x,p in ans.items():
        if ans[(x[0],x[2],x[1],x[3])]!=p:
            raise AssertionError('not transpose invariant')
    for j in range(4):
        if sum(p*x[j] for x,p in ans.items())!=Fraction(r,v):
            raise AssertionError('entry marginal')
    for a,b in ((0,1),(0,2),(1,3),(2,3)):
        if sum(p*x[a]*x[b] for x,p in ans.items())!=Fraction(r*(r-1),v*(v-1)):
            raise AssertionError('shared-row/column second moment')
    if ans[(1,1,1,1)]!=Fraction(lam*(lam-1),v*(v-1)):
        raise AssertionError('rectangle ideal moment')
    return {''.join(map(str,x)):str(p) for x,p in sorted(ans.items())}


def sylvester(order):
    h=[[1]]
    while len(h)<order:
        h=[row+row for row in h]+[row+[-x for x in row] for row in h]
    if len(h)!=order:
        raise ValueError('order must be a power of two')
    return [[(x+1)//2 for x in row[1:]] for row in h[1:]]


def replay():
    controls=[]
    for m in range(2,13):
        v,r,lam=parameters(m)
        for offsets in (set(range(r)),set(range(0,2*r,2))):
            rows=[[int((j-i)%v in offsets) for j in range(v)] for i in range(v)]
            controls.append({'m':m,**energy_and_rectangles(rows,m)})
        ideal_two_by_two(m)
    for m in (2,4,8):
        exact=energy_and_rectangles(sylvester(4*m),m)
        if exact['energy']!=0:
            raise AssertionError('known exact control')
        controls.append({'m':m,'known_sylvester':True,**exact})
    return {'scope':'exact identities and local two-row laws, not global existence',
            'matrix_controls':controls,'local_laws_checked_m':list(range(2,13)),
            'example_m3_local_law':ideal_two_by_two(3),
            'all_controls_passed':True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = replay()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
