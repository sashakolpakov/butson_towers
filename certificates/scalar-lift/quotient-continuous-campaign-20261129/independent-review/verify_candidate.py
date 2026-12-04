"""Independent literal verification of a sampled C6 finite-field core candidate.

No Fourier key or stochastic coverage claim is trusted. Every literal summed
PAF is checked. A valid core still needs its separately verified flat border.
"""
from __future__ import annotations
import argparse,hashlib,json
from itertools import product
from math import isqrt
from pathlib import Path
from time import perf_counter
import numpy as np
from finitefield_helpers import Field

def require(ok,message):
    if not ok:raise ValueError(message)

def prime_power(q):
    require(isinstance(q,int)and not isinstance(q,bool)and q>=3 and q%2,'field order must be an odd prime power')
    for p in range(3,isqrt(q)+1,2):
        if q%p:continue
        n,d=q,0
        while n%p==0:n//=p;d+=1
        require(n==1,'field order is not a prime power')
        return p,d
    return q,1

def remainder(f,g,p):
    out=list(f);d=len(g)-1
    while len(out)>d:
        c=out[-1];offset=len(out)-len(g)
        for j,v in enumerate(g):out[offset+j]=(out[offset+j]-c*v)%p
        while out and out[-1]==0:out.pop()
    return tuple(out)

def irreducible(f,p):
    d=len(f)-1
    return all(remainder(f,tuple(c)+(1,),p)
               for k in range(1,d//2+1)for c in product(range(p),repeat=k))

class ExactField(Field):
    """Reuse audited arithmetic; add deterministic generic prime-power models."""
    def __init__(self,q):
        p,d=prime_power(q)
        if d==1 or q in (9,27):
            super().__init__(q)
        else:
            self.q,self.p,self.degree=q,p,d
            self.poly=next(tuple(c)+(1,)for c in product(range(p),repeat=d)
                           if c[0]and irreducible(tuple(c)+(1,),p))
            self.digits=[tuple((a//p**i)%p for i in range(d))for a in range(q)]
            self.add=np.array([[self.encode(tuple((a+b)%p for a,b in zip(x,y)))
                               for y in self.digits]for x in self.digits],dtype=np.int64)
            self.squares={self.mul(a,a)for a in range(1,q)}
            require(len(self.squares)==(q-1)//2,'finite-field square classes failed')
            self.classes=tuple(0 if a==0 else 1 if a in self.squares else 2 for a in range(q))
            self.representatives=(0,1,next(a for a in range(1,q)if a not in self.squares))
        require(self.degree==1 or irreducible(self.poly,self.p),'field polynomial is reducible')
    def description(self):
        return dict(order=self.q,characteristic=self.p,degree=self.degree,
            monic_polynomial_constant_coefficient_first=list(self.poly),
            element_encoding='base-characteristic polynomial coefficients, constant coefficient first')

def parse_word(value):
    if isinstance(value,str):value=int(value,0 if value.lower().startswith(('0x','0b'))else 10)
    require(isinstance(value,int)and not isinstance(value,bool)and 0<=value<1<<54,
            'each word must be an exact nonnegative 54-bit integer or hex string')
    return value

def twist_word(word,mode):
    out=0
    for i,j in product(range(3),repeat=2):
        a=3-i if i and mode in 'PB' else i;b=3-j if j and mode in 'SB' else j
        out|=((word>>(3*a+b))&1)<<(3*i+j)
    return out

def verify_arrays(p,r,rows,declared_coarse,max_points=20000,metadata=None):
    start=perf_counter();require(6*p*r<=max_points,'literal group exceeds explicit --max-points budget')
    F,R=ExactField(p),ExactField(r);n=6*p*r
    a=np.asarray(rows)
    require(a.shape==(4,6,p,r),'four literal rows must have shape(4,6,p,r)')
    require(a.dtype.kind in ('i','u'),'literal row entries must be exact integers')
    require(bool(np.all((a==1)|(a==-1))),'literal rows must contain only signs')
    a=a.astype(np.int8);coarse=a.sum(axis=(2,3),dtype=np.int64).tolist()
    require(len(declared_coarse)==4 and all(len(x)==6 for x in declared_coarse),'declared coarse rows must have shape4x6')
    require(all(isinstance(v,int)and not isinstance(v,bool)for row in declared_coarse for v in row),'coarse values must be exact integers')
    coarse_match=coarse==declared_coarse
    actual=[];expected=[];mismatches=[]
    row_index=np.arange(4)
    for q,x,y in product(range(6),range(p),range(r)):
        shifted=a[np.ix_(row_index,(np.arange(6)+q)%6,F.add[x],R.add[y])]
        value=int((a*shifted).sum(dtype=np.int64))
        target=4*n if q==x==y==0 else -20 if q==0 else 4
        actual.append(value);expected.append(target)
        if value!=target:mismatches.append(dict(q=q,p_element=x,r_element=y,actual=value,expected=target))
    # Separate compression identity checks the implementation on arbitrary rows.
    cc=[sum(row[j]*row[(j+t)%6]for row in coarse for j in range(6))for t in range(6)]
    require(cc==[sum(actual[t*p*r:(t+1)*p*r])for t in range(6)],'internal compression replay disagrees')
    return dict(schema='literal-C6-field-product-core-verification-v1',
        success=coarse_match and not mismatches,source_valid=coarse_match and not mismatches,
        literal_core_correlations_valid=not mismatches,coarse_matches_declared=coarse_match,
        scope='Literal source-core correlation verification only; a flat border remains required.',
        group_order=n,field_p=F.description(),field_r=R.description(),
        group_element_order='lexicographic(q=0..5,p_element=0..p-1,r_element=0..r-1)',
        conditional_Hadamard_order=4*n+20,hadamard_existence_claimed=False,border_verified=False,
        literal_shifts_checked=n,combined_correlations=actual,expected_correlations=expected,
        mismatch_count=len(mismatches),first_mismatches=mismatches[:32],
        declared_coarse_rows=declared_coarse,reconstructed_coarse_rows=coarse,
        combined_coarse_correlations=cc,compression_identity_verified=True,
        literal_row_negative_bit_sha256=[hashlib.sha256((row<0).astype(np.uint8).tobytes()).hexdigest()for row in a],
        metadata=metadata or {},seconds=perf_counter()-start)

def verify_request(request,max_points=20000):
    p,r=request['p'],request['r'];prime_power(p);prime_power(r)
    require(6*p*r<=max_points,'literal group exceeds explicit --max-points budget')
    F,R=ExactField(p),ExactField(r)
    raw=request.get('words',request.get('packed_words'));require(isinstance(raw,list)and len(raw)==4,'four packed words are required')
    words=list(map(parse_word,raw));perm=request.get('join_pool_permutation',[0,1,2,3])
    require(isinstance(perm,list)and all(isinstance(v,int)and not isinstance(v,bool)for v in perm)
            and sorted(perm)==list(range(4)),'join_pool_permutation must be a permutation of0..3')
    original=[0]*4
    for j,w in enumerate(words):original[perm[j]]=w
    masks=[[((w>>(9*q))&511)for q in range(6)]for w in original]
    rows=np.array([[[[1-2*((masks[i][q]>>(3*F.classes[x]+R.classes[y]))&1)
                        for y in range(r)]for x in range(p)]for q in range(6)]for i in range(4)],dtype=np.int8)
    declared=request.get('coarse_rows',request.get('rows'))
    require(declared is not None,'rows or coarse_rows must declare the original-order4x6 coarse rows')
    if 'coarse_rows'in request and 'rows'in request:require(request['coarse_rows']==request['rows'],'two declared coarse profiles disagree')
    metadata=dict(packed_words_join_order=[hex(w)for w in words],packed_words_original_order=[hex(w)for w in original],
        join_pool_permutation=perm,word_encoding='six9-bit masks at shifts9q; bit3*pclass+rclass is the negative-sign bit',
        source_job=request.get('source_job'),input_encoding='native QR-orbit packed rows',
        field_class_order=['zero','nonzero square','nonsquare'])
    modes=request.get('modes')
    if 'source_modes'in request:
        joined=request['source_modes'];require(len(joined)==4,'source_modes must have four join-order entries')
        restored=['']*4
        for j,mode in enumerate(joined):restored[perm[j]]=mode
        if modes is not None:require(list(modes)==restored,'original and join-order modes disagree')
        modes=restored
    mode_ok=True
    if modes is not None:
        require(len(modes)==4 and all(x in ('R','F','P','S','B')for x in modes),'unknown source mode')
        for mask,mode in zip(masks,modes):
            if mode=='F':continue
            if mode=='R':mode_ok&=mask[4]==mask[2]and mask[5]==mask[1]
            else:mode_ok&=all(mask[-q%6]==twist_word(mask[q],mode)for q in range(6))
        metadata['modes_original_order']=list(modes)
    report=verify_arrays(p,r,rows,declared,max_points,metadata)
    report['declared_mode_constraints_valid']=bool(mode_ok)
    report['source_valid']=report['success']=report['source_valid']and bool(mode_ok)
    return report

def known_control_arrays(path):
    fixture=json.loads(Path(path).read_text());data=fixture['data']
    require(data['group']==[6,57]and data['qgroup']==[6],'expected published TableA2 H1388 control')
    literal=[]
    for text in data['a']:
        bits=bin(int(text,16))[2:].zfill(4*len(text))[:342]
        literal.append([1-2*int(b)for b in bits])
    rows=np.array([[[[row[57*q+(19*x+39*y)%57]for y in range(19)]for x in range(3)]for q in range(6)]for row in literal],dtype=np.int8)
    coarse=[[sum(row[57*q:57*(q+1)])for q in range(6)]for row in literal]
    return rows,coarse,fixture

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    inp=parser.add_mutually_exclusive_group(required=True)
    inp.add_argument('--request',type=Path);inp.add_argument('--known-control',type=Path)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--max-points',type=int,default=20000)
    args=parser.parse_args()
    try:
        if args.request:
            report=verify_request(json.loads(args.request.read_text()),args.max_points)
            report['request_sha256']=hashlib.sha256(args.request.read_bytes()).hexdigest()
        else:
            rows,coarse,f=known_control_arrays(args.known_control)
            report=verify_arrays(3,19,rows,coarse,args.max_points,
                dict(input_encoding='published known-order control, not necessarily the native QR chart',
                    source_url=f['source_url'],source_table=f['source_table'],fixture_sha256=hashlib.sha256(args.known_control.read_bytes()).hexdigest()))
        report['verifier_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        report['finitefield_helpers_sha256']=hashlib.sha256(Path(__file__).with_name('finitefield_helpers.py').read_bytes()).hexdigest()
    except (ValueError,KeyError,TypeError,OSError)as error:
        report=dict(schema='literal-C6-field-product-core-verification-v1',success=False,source_valid=False,
            error=str(error),hadamard_existence_claimed=False,border_verified=False)
    output=args.output/'verification.json'if args.output.is_dir()else args.output
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report.get(k)for k in ('success','source_valid','literal_shifts_checked','mismatch_count','coarse_matches_declared','hadamard_existence_claimed')}))
    return 0 if report['success']else 1

if __name__=='__main__':raise SystemExit(main())
