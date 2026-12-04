"""Literal small controls for a pure V4 order-three source symmetry.

The symmetry acts only on V4 and fixes each of the four rows separately.
This does not exclude coupled N actions or row-permuting symmetries.
"""
from itertools import product
from pathlib import Path
from time import perf_counter
import argparse,hashlib,json

def paf(row,s):
    return tuple(sum(row[q*s+n]*row[(q^h)*s+(n+t)%s]
                     for q in range(4)for n in range(s))
                 for h in range(4)for t in range(s))

def check(s):
    started=perf_counter();zero=[];one=[]
    for b in product((-1,1),repeat=s):
        a=tuple(-v for v in b)
        row=a+b+b+b
        zero.append((row,paf(row,s)))
        for position in range(s):
            altered=list(a);altered[position]*=-1
            row=tuple(altered)+b+b+b
            one.append((row,paf(row,s)))
    target=(16*s,)+(-12,)*(s-1)+(4,)*(3*s)
    checked=0;solutions=0;example=None
    # The literal correlation at (h,0), h!=0, is four times the
    # number of f0=f1 agreements. Thus precisely one row has precisely
    # one agreement. Row permutation lets its role be placed last.
    for triples in product(zero,repeat=3):
        partial=tuple(sum(v[1][j]for v in triples)for j in range(4*s))
        for last in one:
            checked+=1
            if tuple(a+b for a,b in zip(partial,last[1]))==target:
                solutions+=1
                if example is None:example=[v[0]for v in triples]+[last[0]]
    assert checked==s*2**(4*s)
    assert solutions==(16 if s==1 else 0)
    if example is not None:
        assert tuple(sum(paf(row,s)[j]for row in example)for j in range(4*s))==target
    return dict(fibre_size=s,domain=f'V4 x C{s}',
        pure_quotient_order3_fixed_rows=True,
        candidate_quartets_checked_with_exception_role_fixed=checked,
        all_ordered_candidate_quartets_after_agreement_gate=4*checked,
        solutions_with_exception_role_fixed=solutions,
        all_ordered_solutions=4*solutions,
        target_combined_correlations=target,example_rows=example,
        seconds=perf_counter()-started)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('q4-order3-obstruction.json'))
    args=parser.parse_args()
    rows=[check(s)for s in (1,2,3)]
    result=dict(schema='V4-pure-order3-small-regression-v1',success=True,
      scope=__doc__.strip(),
      mathematical_result='For the q4 source equations on V4 x N, no pure quotient order-three automorphism can fix each row when |N|>1.',
      novelty_claimed=False,Lean_verification_claimed=False,
      source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=rows)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
