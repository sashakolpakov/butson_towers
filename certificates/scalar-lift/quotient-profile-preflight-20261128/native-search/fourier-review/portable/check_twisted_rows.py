"""Literal finite-field checks for coupled Q/QR-class symmetry modes.

Diagnostic rows only. No core/Hadamard existence claim.
"""
from pathlib import Path
from itertools import product
import contextlib,hashlib,io,json,random,time
import numpy as np
from finitefield_helpers import Field,literal_check

def twist(mask,mode):
    answer=0
    for i,j in product(range(3),repeat=2):
        a=3-i if i and mode in 'PB' else i
        b=3-j if j and mode in 'SB' else j
        answer|=((mask>>(3*a+b))&1)<<(3*i+j)
    return answer

def energies(mask,p,r):
    wp=(1,(p-1)//2,(p-1)//2);wr=(1,(r-1)//2,(r-1)//2)
    signs=[[1-2*((mask>>(3*i+j))&1)for j in range(3)]for i in range(3)]
    return (sum(wr[j]*sum(wp[i]*signs[i][j]for i in range(3))**2 for j in range(3)),
        sum(wp[i]*sum(wr[j]*signs[i][j]for j in range(3))**2 for i in range(3)))


import argparse

def run(workdir):
    start=time.perf_counter();rng=random.Random(2026112903);records=[]
    fixed={}
    for mode in 'PSB':
        assert all(twist(twist(w,mode),mode)==w for w in range(512))
        fixed[mode]=[w for w in range(512)if twist(w,mode)==w]
        assert len(fixed[mode])==(32 if mode=='B' else 64)
    for p,r in ((7,17),(11,19),(11,9),(27,11),(9,13)):
        F,R=Field(p),Field(r)
        for mode in 'PSB':
            assert all(energies(w,p,r)==energies(twist(w,mode),p,r)for w in range(512))
            w0,w3=rng.choice(fixed[mode]),rng.choice(fixed[mode])
            w1,w2=rng.randrange(512),rng.randrange(512)
            words=(w0,w1,w2,w3,twist(w2,mode),twist(w1,mode))
            cells=np.array([[[1-2*((w>>(3*i+j))&1)for j in range(3)]for i in range(3)]for w in words],dtype=np.int64)
            row=np.array([[[cells[q,F.classes[a],R.classes[b]]for b in range(r)]for a in range(p)]for q in range(6)],dtype=np.int64)
            hp=F.representatives[2] if mode in 'PB' else 1
            hr=R.representatives[2] if mode in 'SB' else 1
            for q,a,b in product(range(6),range(p),range(r)):
                assert row[-q%6,F.mul(hp,a),R.mul(hr,b)]==row[q,a,b]
                assert row[q,F.mul(F.mul(hp,hp),a),R.mul(R.mul(hr,hr),b)]==row[q,a,b]
            coarse=tuple(map(int,row.sum(axis=(1,2))))
            assert all(coarse[q]==coarse[-q%6]for q in range(6))
            ep,er=tuple(int(np.square(row.sum(axis=axis)).sum())for axis in(1,2))
            predicted=tuple(sum(mult*energies(words[q],p,r)[k]for q,mult in enumerate((1,2,2,1)))for k in(0,1))
            assert (ep,er)==predicted
            fourier=literal_check(p,r,words)
            records.append(dict(p=p,r=r,mode=mode,words=words,nonsquare_scalars=[hp,hr],
                literal_points_invariance_checked=6*p*r,
                combined_action_and_its_square_fix_row=True,coarse_Q_reflective=True,
                factor_projection_energies=[ep,er],weighted_four_slot_energies_match=True,
                full_literal_Fourier_identities=fourier))
    report=dict(success=True,scope=__doc__.strip(),checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        fixed_mask_counts={k:len(v)for k,v in fixed.items()},free_bits_per_row={'P':30,'S':30,'B':28},
        all512_mask_projected_energy_checks=512*3*5,literal_rows=len(records),
        literal_points_checked=sum(v['literal_points_invariance_checked']for v in records),
        seconds=time.perf_counter()-start,records=records)
    (workdir/'twisted-literal-check.json').write_text(json.dumps(report,indent=2)+'\n')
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
