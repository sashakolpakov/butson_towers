"""Independently replay every retained residual from literal signed sequences.

Usage: python replay_residuals.py --bundle PATH
No search-engine or frame module is imported.
"""
import argparse,collections,hashlib,json,math
from pathlib import Path
import numpy as np

def run(bundle):
    result={}
    for folder in sorted(bundle.iterdir()):
        raw=folder/'residuals.jsonl'
        if not raw.exists():continue
        rows=[json.loads(s) for s in raw.read_text().splitlines()]
        summary=json.loads((folder/'summary.json').read_text())
        assert hashlib.sha256(raw.read_bytes()).hexdigest()==summary['raw_sha256']
        p,m,mu=(rows[0][k] for k in ['p','m','mu'])
        index=np.zeros(p,dtype=np.int64);phase=np.zeros(p,dtype=np.int64)
        used={0};i=1
        for x in range(1,p):
            if x in used:continue
            y=x
            for k in range(m):
                assert y not in used
                used.add(y);index[y]=i;phase[y]=k%3;y=y*mu%p
            assert y==x;i+=1
        assert len(used)==p
        shifts=[];used={0}
        for s in range(1,p):
            if s in used:continue
            shifts.append(s);y=s;orbit=set()
            for _ in range(m):
                orbit.update((y,-y%p));y=y*mu%p
            assert len(orbit)==2*m
            used.update(orbit)
        values=[]
        for r in rows:
            assert (r['p'],r['m'],r['mu'])==(p,m,mu) and len(r['states'])==i
            states=np.asarray(r['states'],dtype=np.int64)[index]
            axes=states//2
            coord=np.where(axes==0,0,1+(axes-1+phase)%3)
            literal=np.zeros((4,p),dtype=np.int64)
            literal[coord,np.arange(p)]=1-2*(states%2)
            c=[int(np.sum(literal*np.roll(literal,-s,axis=1))) for s in shifts]
            assert c==r['correlations'] and all(v%8==0 for v in c) and sum(c)==0
            assert int(np.sum(literal.sum(axis=1)**2))==p
            # The planted zero additionally receives every nonzero cyclic shift.
            if not any(c):
                assert all(int(np.sum(literal*np.roll(literal,-s,axis=1)))==0 for s in range(1,p))
            values.append(c)
        a=np.asarray(values,dtype=np.int64)
        assert len(rows)==summary['records']
        assert int(np.sum(np.all(a==0,axis=1)))==summary['all_zero_residual_records']
        assert {str(k):v for k,v in sorted(collections.Counter(map(int,np.count_nonzero(a,axis=1))).items())}==summary['nonzero_coordinate_histogram']
        energy=np.sum(a*a,axis=1)
        assert int(energy.min())==summary['squared_residual_energy_min']
        assert float(np.median(energy))==summary['squared_residual_energy_median']
        assert int(energy.max())==summary['squared_residual_energy_max']
        for q,n in summary['all_zero_modulus_record_counts'].items():
            assert int(np.sum(np.all(a%int(q)==0,axis=1)))==n
        assert math.gcd(*map(int,a.ravel()))==summary['entry_gcd']
        words=[sum((int(v//8)%2)<<j for j,v in enumerate(row)) for row in a]
        piv={}
        for w in words[1:]:
            v=w^words[0]
            while v:
                j=v.bit_length()-1
                if j not in piv:piv[j]=v;break
                v^=piv[j]
        v=words[0]
        while v and v.bit_length()-1 in piv:v^=piv[v.bit_length()-1]
        assert len(piv)==summary['C_div_8_mod_2_sample_affine_dimension']
        assert (v==0)==summary['zero_in_C_div_8_mod_2_sample_affine_hull']
        result[folder.name]={'literal_records_replayed':len(rows),'shift_representatives':len(shifts),'zero_residuals':int(np.sum(np.all(a==0,axis=1)))}
    assert len(result)==6
    print(json.dumps({'all_literal_replays_passed':True,'cases':result},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bundle',type=Path,default=Path(__file__).resolve().parent)
    run(p.parse_args().bundle)
