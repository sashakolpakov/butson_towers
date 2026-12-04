"""Independent literal replay of Hexagon2611.00637v1 TableA2 q6/q8controls."""
from pathlib import Path
from itertools import product
import hashlib,json,time
import numpy as np

BASE=Path(__file__).resolve().parent
DATA1436=dict(group=(2,2,8,11),qgroup=(2,2,2),picoords=(0,1,2),
 a=['7FFB8A8EAE2A3BB8A006E2801B8B716E2DC5475FF91D800B8B7151DA3B475FFD1D801B8A8E91DDC5475FF91D',
'DC5B89712E25C44757111D23B4757111DA3A4757111D23A47571400DC4B888EBFF23AB8A8E91D5C4475712E2',
'DC54768ED1DDC5B8A8EEE2A3B4768ED1DA3BB8A8EEE2A3BB8A8ED1DDC5B8A8EEE2DC5B8B716E2A3B477712E2',
'FFF4757111D8014748EAE2DC5B888EEE2DC44748EAE2DC44748E91DDC5B888ED1D5C4B8A8E91D23AB8B712E2'],
 D='2EAA2DB8 4ECC56E4 36967293 4BC32B87 59995C9A 71F063E8 35A51DC5 6C63744B 3A5C394E 782D6A35 65564D36 471D2759 1B721E71 172B532E 72878E6A 5C93B174 56E8C953 2BC5D139 63B8B427 2D9ACA4D 1DE4A61E 66719A9C 5A36C58D 3C5987A3 692E93D2 0F35E8E2 334BE4D4 554EB8A9',
 E='AC1D95A9 8EC94B87 D21747D1 9AA3B11B 6C272B4D 72593963 74E1C535 554EE18B 33B4598D 69B82793 C36A172D 99D4A365 0F3AC971 A5C61D53 C6F0ACC9 3A668EA3 B4AA72E1 6ACCD259 B85A6C1D 4E967427 D43C9A17 C96578B1 598B9CC5 2753B295 E193CA2B 178D2E39 1D71564B A32DE447')
DATA1388=dict(group=(6,57),qgroup=(6,),picoords=(0,),
 a=['CB75096EA12DD4497A47D0345C95EB2BD8B60E302EB8B69914B7824CFA00BA3958CDB9F7FA12266EE31230',
'3A6E275CE0E90C63E4F188085CFCEA00E073E357E5CB3681ADBC816C98CA543CA398DBAD72DF43C8A39488',
'1E41D54A533D911C538AA4B325D8794BBC448CD75049EA1B2D4267A828C18FA7E93940D0C408BA6E345DE4',
'F11B3EB04AC0DA71A98D908375EC032F7E1E0C842C6AEE9B849E4608A4509F115961BD575E98D3401707C4'],
 D='6B8D34 4C79A6 68E4D3 4F169A 5B21CD 3691D6 58DA5C 356C9C 674A47 2E6378 64B70D 2D98E9 3A5D0B 393666 1EC6A5 1DAB13 71C3AA 723AB1 56AC6A 555571',
 E='6AC64E 4E52F1 6938CB 4DA719 59CCB2 35CA69 587B2C 34769A 67499C 2E6D23 64BC74 2D93A6 7326A5 729B13 1F2A56 1E9C8D 3AA1F8 395555 54E1C7 57156A')

def signs_hex(s,N):
    assert len(s)*4>=N
    return np.array([1-2*int(b) for b in bin(int(s,16))[2:].zfill(4*len(s))[:N]],dtype=np.int64)

def geometry(dims):
    el=list(product(*(range(x) for x in dims)));ix={x:i for i,x in enumerate(el)}
    diff=np.array([[ix[tuple((y[k]-x[k])%dims[k] for k in range(len(dims)))] for y in el] for x in el])
    rev=[ix[tuple(-a%q for a,q in zip(x,dims))] for x in el]
    return el,ix,diff,rev

def gs(rows,diff,rev):
    A,B,C,D=[r[diff] for r in rows]
    return np.block([[A,B[:,rev],C[:,rev],D[:,rev]],[-B[:,rev],A,D.T[:,rev],-C.T[:,rev]],[-C[:,rev],-D.T[:,rev],A,B.T[:,rev]],[-D[:,rev],C.T[:,rev],-B.T[:,rev],A]])

def gram_integer(H):
    N=len(H);words=[int.from_bytes(r.tobytes(),'little') for r in np.packbits(H<0,axis=1,bitorder='little')]
    for i in range(N):
     for j in range(i):assert (words[i]^words[j]).bit_count()==N//2,(i,j)
    return N*(N-1)//2

def build(data,N):
    started=time.monotonic();el,ix,diff,rev=geometry(data['group']);qe,qix,qd,qr=geometry(data['qgroup']);g=len(el);q=len(qe);b=4*(q-1)
    assert 4*g+b==N
    rows=np.array([signs_hex(s,g) for s in data['a']])
    pi=np.array([qix[tuple(x[j]%dim for j,dim in zip(data['picoords'],data['qgroup']))] for x in el])
    corr=[]
    for s in range(g):
        val=int(np.sum(rows*rows[:,diff[s]]));want=4*g if s==0 else (-b if pi[s]==0 else 4)
        assert val==want,(N,'core',s,val,want)
        corr.append(val)
    beta=np.array([[int(row[pi==c].sum()) for c in range(q)] for row in rows])
    Kbeta=gs(beta,qd,qr);K=gs(rows,diff,rev)
    Dq=np.array([signs_hex(s,4*q) for s in data['D'].split()]).T
    Eq=np.array([signs_hex(s,4*q) for s in data['E'].split()])
    assert Dq.shape==(4*q,b) and Eq.shape==(b,4*q)
    assert np.array_equal(Dq.T@Dq,4*q*np.eye(b,dtype=np.int64))
    assert np.array_equal(Eq@Eq.T,4*q*np.eye(b,dtype=np.int64))
    numer=-(Eq@Kbeta.T@Dq);assert np.all(numer%(4*q)==0)
    corner=numer//(4*q);assert np.all(abs(corner)==1)
    pull=np.concatenate([f*q+pi for f in range(4)])
    H=np.block([[corner,Eq[:,pull]],[Dq[pull],K]]).astype(np.int8)
    assert np.all(abs(H)==1)
    pairs=gram_integer(H)
    path=BASE/f'H{N}-tableA2.npy';np.save(path,H)
    record=dict(order=N,group=data['group'],quotient=data['qgroup'],border=b,core_size=g,row_sums=rows.sum(axis=1).tolist(),
      core_all_shifts_checked=g,corner_all_entries_signs=True,frame_orthogonality_checked=True,
      full_integer_Gram_verified=True,all_distinct_row_pairs_checked=pairs,literal_int8_sha256=hashlib.sha256(H.tobytes()).hexdigest(),seconds=time.monotonic()-started,
      source_url='https://hexagonmath.org/pdf/2611.00637v1',source_table='A2',scope='Printedknown-orderpositivecontrol; noH5752claim.')
    if (BASE/'H1436.npy').exists() and N==1436:
        P=np.load(BASE/'H1436.npy')
        def norm(A):return A*A[:,0:1]*A[0:1,:]*A[0,0]
        record['PNG_equal_up_to_row_column_signs']=bool(np.array_equal(norm(H),norm(P)))
        record['PNG_transpose_equal_up_to_row_column_signs']=bool(np.array_equal(norm(H.T),norm(P)))
    (BASE/f'H{N}-tableA2-proof.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2))
    return H

if __name__=='__main__':
    build(DATA1436,1436);build(DATA1388,1388)
