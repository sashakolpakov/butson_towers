"""Replay a published bordered control and its quotient-catalogue membership.

Python standard library only. The default checks literal core correlations
and finite border identities. --full-gram additionally assembles bit rows
and checks every distinct pair of rows of the known-order matrix.
"""
from __future__ import annotations
import argparse,hashlib,json
from itertools import product
from math import prod
from pathlib import Path
from time import perf_counter
try:
    from .quotient_profiles import build_catalogue,canonical_profile
except ImportError:
    from quotient_profiles import build_catalogue,canonical_profile

def require(condition,message):
    if not condition:raise ValueError(message)

def signs_hex(text,n):
    require(len(text)*4>=n,'hex row too short')
    bits=bin(int(text,16))[2:].zfill(4*len(text))[:n]
    return [1-2*int(v)for v in bits]

def transpose(A):return list(map(list,zip(*A)))
def mm(A,B):
    columns=transpose(B)
    return [[sum(a*b for a,b in zip(row,col))for col in columns]for row in A]
def scaled_identity(n,scale):return [[scale*int(i==j)for j in range(n)]for i in range(n)]

def geometry(moduli):
    points=list(product(*(range(n)for n in moduli)));index={g:i for i,g in enumerate(points)}
    diffs=[[index[tuple((b-a)%n for a,b,n in zip(g,h,moduli))]for h in points]for g in points]
    sums=[[index[tuple((a+b)%n for a,b,n in zip(g,h,moduli))]for h in points]for g in points]
    negative=[index[tuple(-a%n for a,n in zip(g,moduli))]for g in points]
    return points,diffs,sums,negative

def gs_entry(rows,diff,sums,negative,block_row,block_col,u,v):
    if block_row==block_col:return rows[0][diff[u][v]]
    # Same Goethals--Seidel convention as the published control recipe.
    entry=((0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0))[block_row][block_col]
    sign=((1,1,1,1),(-1,1,1,-1),(-1,-1,1,1),(-1,1,-1,1))[block_row][block_col]
    position=negative[sums[u][v]]if block_row==0 or block_col==0 else sums[u][v]
    return sign*rows[entry][position]

def verify(fixture_path,full_gram=False):
    start=perf_counter();fixture_path=Path(fixture_path)
    f=json.loads(fixture_path.read_text());d=f['data'];moduli=tuple(d['group']);qmod=tuple(d['qgroup'])
    points,diff,sums,negative=geometry(moduli);g=len(points)
    qp,qd,qs,qn=geometry(qmod);q=len(qp);s=g//q;b=4*(q-1);order=4*g+b
    qindex={x:i for i,x in enumerate(qp)}
    pi=[qindex[tuple(x[j]%n for j,n in zip(d['picoords'],qmod))]for x in points]
    rows=[signs_hex(row,g)for row in d['a']]
    for t in range(g):
        actual=sum(row[j]*row[diff[t][j]]for row in rows for j in range(g))
        target=4*g if t==0 else -b if pi[t]==0 else 4
        require(actual==target,f'core correlation failed at shift {t}')
    beta=[[sum(row[j]for j in range(g)if pi[j]==t)for t in range(q)]for row in rows]
    catalogue=build_catalogue(s,qmod)
    require(canonical_profile(beta,qmod)in {tuple(map(tuple,p['rows']))for p in catalogue['profiles']},'known control absent from catalogue')
    K=[[gs_entry(beta,qd,qs,qn,i//q,j//q,i%q,j%q)for j in range(4*q)]for i in range(4*q)]
    D=transpose([signs_hex(text,4*q)for text in d['D'].split()])
    E=[signs_hex(text,4*q)for text in d['E'].split()]
    require(len(D)==4*q and len(D[0])==b and len(E)==b and len(E[0])==4*q,'border dimensions differ')
    require(mm(transpose(D),D)==scaled_identity(b,4*q),'D frame Gram failed')
    require(mm(E,transpose(E))==scaled_identity(b,4*q),'E frame Gram failed')
    projector=[[4*(q*int(i==j)-int(i//q==j//q))for j in range(4*q)]for i in range(4*q)]
    require(mm(D,transpose(D))==mm(transpose(E),E)==projector,'balanced projectors failed')
    numerator=mm(mm(E,transpose(K)),D)
    require(all(x%(4*q)==0 for row in numerator for x in row),'nonintegral corner')
    C=[[-x//(4*q)for x in row]for row in numerator]
    require(all(abs(x)==1 for row in C for x in row),'corner is not a sign matrix')
    require(mm(C,transpose(C))==scaled_identity(b,b),'corner Gram failed')
    left=mm(C,transpose(D));right=mm(E,transpose(K))
    require(all(a+c==0 for u,v in zip(left,right)for a,c in zip(u,v)),'border cross term failed')
    checked_pairs=0;matrix_sha=None
    if full_gram:
        bit_rows=[];digest=hashlib.sha256()
        def retain(row):
            require(len(row)==order and all(abs(x)==1 for x in row),'invalid final row')
            bits=0
            for x in row:bits=(bits<<1)|int(x<0)
            bit_rows.append(bits);digest.update(bytes(x%256 for x in row))
        for i in range(b):retain(C[i]+[E[i][block*q+pi[u]]for block in range(4)for u in range(g)])
        for block in range(4):
            for u in range(g):
                retain(D[block*q+pi[u]]+[gs_entry(rows,diff,sums,negative,block,j,u,v)for j in range(4)for v in range(g)])
        for i,row in enumerate(bit_rows):
            for other in bit_rows[:i]:
                require((row^other).bit_count()==order//2,'full integer Gram failed')
                checked_pairs+=1
        matrix_sha=digest.hexdigest()
    return dict(scope='Replay of a published known-order control; no new-order claim',source_url=f['source_url'],source_table=f['source_table'],
        order=order,quotient_moduli=qmod,fibre_size=s,literal_core_shifts_checked=g,
        compressed_rows=beta,catalogue_profiles=catalogue['statistics']['profiles'],catalogue_membership=True,
        finite_border_identities_verified=True,full_Gram_checked=full_gram,distinct_row_pairs_checked=checked_pairs,
        literal_int8_sha256=matrix_sha,fixture_sha256=hashlib.sha256(fixture_path.read_bytes()).hexdigest(),seconds=perf_counter()-start)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--fixture',type=Path,required=True)
    p.add_argument('--full-gram',action='store_true');p.add_argument('--output',type=Path);a=p.parse_args()
    result=verify(a.fixture,a.full_gram);data=json.dumps(result,indent=2)+'\n'
    if a.output:a.output.write_text(data)
    print(data,end='')
if __name__=='__main__':main()
