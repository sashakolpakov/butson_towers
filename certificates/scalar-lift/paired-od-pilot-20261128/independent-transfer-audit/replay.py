from pathlib import Path
import sys,time,json,hashlib,runpy
import numpy as np
P=Path('/tmp/paired-od-stage');sys.path.insert(0,str(P))
from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer
fixture=runpy.run_path(str(P/'tests/test_paired_od.py'))['fixture']
started=time.monotonic()
OUT=Path('/tmp/paired-od-independent-audit');OUT.mkdir(exist_ok=True)

# Independently form every small input entry directly as a coefficient-OD
# Kronecker substitution, then explicitly apply the certified pairings.
F=fixture();L=F.template;w=F.w
circs=[np.array([[row[(c-r)%w] for c in range(w)] for r in range(w)],dtype=np.int64) for row in F.rows]
raw=sum(np.kron(np.where(abs(L)==j+1,np.sign(L),0),circs[j]) for j in range(4))
rp=np.array([int(a)*w+i for pair in F.row_pairs for i in range(w) for a in pair])
cp=np.array([int(a)*w+i for pair in F.column_pairs for i in range(w) for a in pair])
literal=raw[np.ix_(rp,cp)]
assert np.array_equal(literal,F.entries(np.arange(60)[:,None],np.arange(60)[None,:]))
assert np.array_equal(literal@literal.T,60*np.eye(60,dtype=np.int64))
assert np.all(np.prod(literal.reshape(30,2,30,2),axis=(1,3))==-1)

# Build the transfer by explicit Kronecker sectors and a single displayed
# permutation, independently of PaleyPairedTransfer.entries.
T=PaleyPairedTransfer(F,31);q=T.q;k=q-1;n=k//2
H2=np.array([[1,1],[1,-1]],dtype=np.int64)
J=np.ones((2,2),dtype=np.int64);Pi=np.array([[1,-1],[-1,1]],dtype=np.int64)
halves=T.halves
Q=T.chi[(halves[None,:]-halves[:,None])%q]
chi=T.chi[halves]
assert np.array_equal(Q@Q.T,q*np.eye(k,dtype=np.int64)-np.ones((k,k),dtype=np.int64)-np.outer(chi,chi))
D=np.kron(np.eye(k,dtype=np.int64),H2)
Fp=-(D@literal@D).T//2
assert np.array_equal(2*Fp,-(D@literal@D).T) and np.all(abs(Fp)==1)
Vcanonical=np.block([[D,literal],[Fp,D]])
Ucanonical=np.kron(np.eye(2,dtype=np.int64),np.kron(Q,H2))
perm=np.array([c*(2*k)+2*(s*n+r)+h for s in range(2) for h in range(2) for c in range(2) for r in range(n)])
U=Ucanonical[np.ix_(perm,perm)];V=Vcanonical[np.ix_(perm,perm)]
Lbulk=np.kron(np.eye(8,dtype=np.int64),np.ones((n,n),dtype=np.int64))
assert np.array_equal(U@U.T,2*q*np.eye(4*k,dtype=np.int64)-4*Lbulk)
assert np.array_equal(V@V.T,2*q*np.eye(4*k,dtype=np.int64))
assert np.all((U!=0)^(V!=0))
bulk=np.kron(U,J)+np.kron(V,Pi)
R=np.repeat(T.Z,2*n,axis=1);C=np.repeat(T.Zprime,2*n,axis=0)
explicit=np.block([[T.B,R],[C,bulk]])
entry=T.dense(max_order=248).astype(np.int64)
assert np.array_equal(explicit,entry)
assert np.array_equal(explicit@explicit.T,248*np.eye(248,dtype=np.int64))
assert np.all(T.B@C.T+R@bulk.T==0)
assert np.array_equal(T.B@T.B.T+R@R.T,8*q*np.eye(8,dtype=np.int64))
assert np.array_equal(C@C.T+bulk@bulk.T,8*q*np.eye(8*k,dtype=np.int64))
small=dict(order=248,input_order=60,input_entries_independently_rebuilt=3600,final_entries_independently_rebuilt=248**2,full_integer_Gram_verified=True,U_Gram_verified=True,V_Gram_verified=True,border_core_cross_cancellation_verified=True)

large=[]
for N in (26968,41368,42808):
    p=P/'evidence'/f'H{N}-compact.npz'
    cert=json.loads((P/'evidence'/f'H{N}-compact.json').read_text())
    with np.load(p) as a:
        f=PairedOD(a['template'],a['WT_rows'],a['row_pairs'],a['column_pairs'])
    # All coefficients are recomputed; no dense large input or endpoint.
    fp=f.verify();t=PaleyPairedTransfer(f,N//8);tp=t.verify()
    assert fp==cert['paired_input_verification'] and tp==cert['transfer_verification']
    rows=f.rows
    assert hashlib.sha256(rows.astype(np.int8).tobytes()).hexdigest()==cert['WT_rows_int8_sha256']
    independent=Path('/tmp/paired-OD-primary-audit-20261128')/f'Turyn-WT{f.w}-repeated-verified.json'
    assert rows.tolist()==json.loads(independent.read_text())['literal_rows']
    # Independently regenerate the reported complete finite coordinate sample.
    rng=np.random.default_rng(1093)
    coord=np.r_[np.arange(8),8+np.arange(8)*(2*t.n),np.array([t.order-1])]
    grid=t.entries(coord[:,None],coord[None,:]);ri=rng.integers(t.order,size=10000);ci=rng.integers(t.order,size=10000);vals=t.entries(ri,ci)
    digest=hashlib.sha256(grid.astype(np.int8).tobytes()+vals.astype(np.int8).tobytes()).hexdigest()
    assert digest==cert['entry_replay_sha256']
    large.append(dict(order=N,width=f.w,full_input_Gram_coefficients_checked=fp['all_block_circulant_Gram_coefficients_checked'],all_Paley_correlations_checked=t.q,all_half_row_sums_checked=t.q-1,independent_WT_literal_match=True,entry_sample_hash_match=True,dense_final_matrix_allocated=False,novelty_status='unassessed'))
report=dict(passed=True,scope='Independent algebra review and explicit small Kronecker-sector reconstruction; full compact finite-identity replay of three endpoints. No large dense matrix and no novelty claim.',small=small,compact_endpoint_replays=large,seconds=time.monotonic()-started,module_sha256=hashlib.sha256((P/'experiments/scalar_lift/paired_od.py').read_bytes()).hexdigest())
(OUT/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
