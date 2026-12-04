"""Exact full-C6 eight-basis norm checks, including dependent Gauss roots.

Diagnostic rows only. No source/core/Hadamard existence is claimed.
"""
from pathlib import Path
from itertools import product
import contextlib,hashlib,io,json,random,time
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    from check_fourier_keys import Field

PHASE=((2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1))
def ring_mul(x,y,p,r):
    ep=-1 if p%4==3 else 1;er=-1 if r%4==3 else 1
    z=[0]*8
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            u=(i>>2)+(j>>2);v=((i>>1)&1)+((j>>1)&1);w=(i&1)+(j&1)
            idx=((u%2)<<2)|((v%2)<<1)|(w%2)
            z[idx]+=a*b*(ep*p if u>=2 else 1)*(er*r if v>=2 else 1)*(-3 if w>=2 else 1)
    return tuple(z)
def star_sign(i,p,r):
    ep=-1 if p%4==3 else 1;er=-1 if r%4==3 else 1
    return ep**(i>>2)*er**((i>>1)&1)*(-1)**(i&1)
def norm(x,p,r):
    result=ring_mul(x,tuple(a*star_sign(i,p,r)for i,a in enumerate(x)),p,r)
    assert all(v==0 for i,v in enumerate(result)if star_sign(i,p,r)==-1)
    assert result[0]==sum(a*a*p**(i>>2)*r**((i>>1)&1)*3**(i&1)for i,a in enumerate(x))
    return result
def eight_transform(cells,p,r,k,b,c):
    answer=[0]*8;wp=(1,(p-1)//2,(p-1)//2);wr=(1,(r-1)//2,(r-1)//2)
    for iq,i,j in product(range(6),range(3),range(3)):
        pp=(2*wp[i],0)if not b else((2,0),(-1,1),(-1,-1))[i]
        rr=(2*wr[j],0)if not c else((2,0),(-1,1),(-1,-1))[j]
        phase=PHASE[(k*iq)%6]
        a=int(cells[iq,i,j])
        for u,v,w in product(range(2),repeat=3):
            answer[(u<<2)|(v<<1)|w]+=a*pp[u]*rr[v]*phase[w]
    return tuple(answer)
def literal_check(p,r,words):
    F,R=Field(p),Field(r)
    cells=np.array([[[1-2*((word>>(3*i+j))&1)for j in range(3)]for i in range(3)]for word in words],dtype=np.int64)
    row=np.array([[[cells[q,F.classes[a],R.classes[b]]for b in range(r)]for a in range(p)]for q in range(6)],dtype=np.int64)
    corr=np.zeros((6,p,r),dtype=np.int64)
    for q,a,b in product(range(6),range(p),range(r)):
        shifted=row[np.ix_((np.arange(6)+q)%6,F.add[a],R.add[b])]
        corr[q,a,b]=(row*shifted).sum(dtype=np.int64)
    ccell=np.array([[[corr[q,a,b]for b in R.representatives]for a in F.representatives]for q in range(6)],dtype=np.int64)
    for q,a,b in product(range(6),range(p),range(r)):
        assert corr[q,a,b]==ccell[q,F.classes[a],R.classes[b]]
    expected=[]
    ep=-1 if p%4==3 else 1;er=-1 if r%4==3 else 1
    for k,b,c in product(range(6),range(2),range(2)):
        z=eight_transform(cells,p,r,k,b,c);nn=norm(z,p,r)
        cc=eight_transform(ccell,p,r,k,b,c)
        assert nn==tuple(8*v for v in cc),(p,r,k,b,c,z,nn,cc)
        # Four frequencies suffice when all N-character labels are retained.
        if k in (1,2):
            # Sign changes of the imaginary N-Gauss roots implement -alpha.
            mirrored=norm(eight_transform(cells,p,r,6-k,b,c),p,r)
            adjusted=tuple(v*ep**(i>>2)*er**((i>>1)&1)for i,v in enumerate(nn))
            assert mirrored==adjusted
        expected.append(dict(q_frequency=k,p_nontrivial=b,r_nontrivial=c,
            eight_transform=z,norm_coefficients=nn))
    return dict(p=p,r=r,field_model='additive finite fields F_p x F_r',words=words,
        literal_shifts_checked=6*p*r,formal_frequency_cases_checked=24,
        exact_literal_correlation_identity=True,expected_native=expected)


import argparse

def run(workdir):
    start=time.perf_counter();rng=random.Random(2026112901);records=[]
    for p,r in ((3,5),(7,17),(11,19),(11,9),(27,11),(9,13)):
        for _ in range(2):records.append(literal_check(p,r,[rng.randrange(512)for q in range(6)]))
    for p,r in ((3,5),(7,17),(11,19),(11,9),(27,11),(9,13)):
        for _ in range(1000):norm(tuple(rng.randrange(-20,21)for i in range(8)),p,r)
    report=dict(success=True,scope=__doc__.strip(),checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        exact_symbolic_norm_cases=6000,literal_rows=len(records),
        literal_shifts_checked=sum(v['literal_shifts_checked']for v in records),
        formal_frequency_cases_checked=sum(v['formal_frequency_cases_checked']for v in records),
        seconds=time.perf_counter()-start,records=records)
    (workdir/'full-q-literal-symbolic-check.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items()if k!='records'}))
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir",type=Path,required=True,help="write diagnostic output only in this directory")
    args=parser.parse_args()
    args.workdir.mkdir(parents=True,exist_ok=True)
    run(args.workdir)

if __name__=="__main__":
    main()
