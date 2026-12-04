"""Pure finite-field diagnostic helpers; importing writes no reports."""

from itertools import product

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
