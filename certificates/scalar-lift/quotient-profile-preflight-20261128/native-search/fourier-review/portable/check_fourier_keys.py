"""Independent exact Gauss-key checks using literal finite-field correlations.

This script constructs diagnostic rows, not Hadamard witnesses. It uses
actual F9/F27 additive arithmetic, never cyclic Z9/Z27 substitutions.
"""
from pathlib import Path
from itertools import product
import hashlib,json,random,time
import numpy as np

class Field:
    def __init__(self,q):
        self.q=q
        if q==9:self.p,self.degree,self.poly=3,2,(1,0,1)
        elif q==27:self.p,self.degree,self.poly=3,3,(1,2,0,1)
        else:self.p,self.degree,self.poly=q,1,(0,1)
        self.digits=[tuple((a//self.p**i)%self.p for i in range(self.degree)) for a in range(q)]
        self.add=np.array([[self.encode(tuple((a+b)%self.p for a,b in zip(x,y))) for y in self.digits]for x in self.digits])
        self.squares={self.mul(a,a) for a in range(1,q)}
        assert len(self.squares)==(q-1)//2
        self.classes=tuple(0 if a==0 else 1 if a in self.squares else 2 for a in range(q))
        self.representatives=(0,1,next(a for a in range(1,q)if a not in self.squares))
    def encode(self,c):return sum(a*self.p**i for i,a in enumerate(c))
    def mul(self,a,b):
        if self.degree==1:return a*b%self.p
        coeff=[0]*(2*self.degree-1)
        for i,x in enumerate(self.digits[a]):
            for j,y in enumerate(self.digits[b]):coeff[i+j]=(coeff[i+j]+x*y)%self.p
        for k in range(len(coeff)-1,self.degree-1,-1):
            c=coeff[k]
            for i in range(self.degree):coeff[k-self.degree+i]=(coeff[k-self.degree+i]-c*self.poly[i])%self.p
        return self.encode(coeff[:self.degree])

def mul(a,b,p,r):
    ep,er=(-1 if p%4==3 else 1),(-1 if r%4==3 else 1)
    z=[0]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            u=(i>>1)+(j>>1);v=(i&1)+(j&1)
            z[((u%2)<<1)|(v%2)]+=x*y*(ep*p if u>=2 else 1)*(er*r if v>=2 else 1)
    return tuple(z)

def norm(z,p,r):
    ep,er=(-1 if p%4==3 else 1),(-1 if r%4==3 else 1)
    A,B,C,D=z
    direct=mul(z,(A,er*B,ep*C,ep*er*D),p,r)
    predicted=(A*A+r*B*B+p*C*C+p*r*D*D,
        (1+er)*(A*B+p*C*D),
        (1+ep)*(A*C+r*B*D),
        (1+ep*er)*A*D+(ep+er)*B*C)
    assert direct==predicted
    return direct

QCOEF=((1,2,2,1),(1,1,-1,-1),(1,-1,-1,1),(1,-2,2,-1))
def four_transform(cells,p,r,k,b,c):
    answer=[0]*4
    wp=(1,(p-1)//2,(p-1)//2);wr=(1,(r-1)//2,(r-1)//2)
    for iq,i,j in product(range(4),range(3),range(3)):
        # A period is represented by its doubled coefficient pair.
        pp=(2*wp[i],0)if not b else((2,0),(-1,1),(-1,-1))[i]
        rr=(2*wr[j],0)if not c else((2,0),(-1,1),(-1,-1))[j]
        factor=QCOEF[k][iq]*int(cells[iq,i,j])
        answer[0]+=factor*pp[0]*rr[0];answer[1]+=factor*pp[0]*rr[1]
        answer[2]+=factor*pp[1]*rr[0];answer[3]+=factor*pp[1]*rr[1]
    return tuple(answer)

def literal_check(p,r,words):
    F,R=Field(p),Field(r)
    cells=np.array([[[1-2*((word>>(3*i+j))&1)for j in range(3)]for i in range(3)]for word in words],dtype=np.int64)
    qorbit=(0,1,2,3,2,1)
    row=np.array([[[cells[qorbit[q],F.classes[a],R.classes[b]]for b in range(r)]for a in range(p)]for q in range(6)],dtype=np.int64)
    corr=np.zeros((6,p,r),dtype=np.int64)
    for q,a,b in product(range(6),range(p),range(r)):
        shifted=row[np.ix_((np.arange(6)+q)%6,F.add[a],R.add[b])]
        corr[q,a,b]=(row*shifted).sum(dtype=np.int64)
    ccell=np.array([[[corr[q,a,b]for b in R.representatives]for a in F.representatives]for q in range(4)],dtype=np.int64)
    for q,a,b in product(range(6),range(p),range(r)):
        assert corr[q,a,b]==ccell[qorbit[q],F.classes[a],R.classes[b]]
    expected=[]
    for k,b,c in product(range(4),range(2),range(2)):
        z=four_transform(cells,p,r,k,b,c)
        nn=norm(z,p,r)
        cc=four_transform(ccell,p,r,k,b,c)
        assert nn==tuple(4*v for v in cc),(p,r,words,k,b,c,z,nn,cc)
        expected.append(dict(q_frequency=k,p_nontrivial=b,r_nontrivial=c,
            four_transform=z,norm_coefficients=nn))
    return dict(p=p,r=r,field_model='additive finite fields F_p x F_r',
        words=words,literal_shifts_checked=6*p*r,formal_frequency_cases_checked=16,
        exact_literal_correlation_identity=True,expected_native=expected)


import argparse

def run(workdir):
    start=time.perf_counter();rng=random.Random(20261129)
    records=[]
    for p,r in ((7,17),(11,19),(11,9),(27,11),(9,13)):
        for _ in range(2):records.append(literal_check(p,r,[rng.randrange(512)for q in range(4)]))
    for p,r in ((7,17),(11,19),(11,9),(27,11),(9,13)):
        for _ in range(1000):norm(tuple(rng.randrange(-50,51)for _ in range(4)),p,r)
    report=dict(success=True,scope='single-row finite-field Fourier diagnostics only; no core or matrix existence claim',
        checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        exact_symbolic_norm_cases=5000,literal_rows=len(records),
        literal_shifts_checked=sum(v['literal_shifts_checked']for v in records),
        formal_frequency_cases_checked=sum(v['formal_frequency_cases_checked']for v in records),
        seconds=time.perf_counter()-start,records=records)
    (workdir/'literal-symbolic-check.json').write_text(json.dumps(report,indent=2)+'\n')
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
