from pathlib import Path
import numpy as np
import hashlib,json,time
base=Path(__file__).resolve().parent
source=base/'4792/evidence/sh598.sp2';raw=source.read_bytes();lines=raw.splitlines();N=598
assert len(lines)==N and all(len(s)==N and set(s)<=set(b'01234567') for s in lines)
d=np.frombuffer(b''.join(lines),dtype=np.uint8).reshape(N,N)-48
s0=1-2*(d.astype(np.int8)&1);s1=1-2*((d.astype(np.int8)>>1)&1);sw=1-2*((d.astype(np.int8)>>2)&1)
F=np.empty((2*N,2*N),dtype=np.int8)
F[0::2,0::2]=s0;F[0::2,1::2]=s0*sw
F[1::2,0::2]=s1;F[1::2,1::2]=-s1*sw
assert np.all(F[0::2,0::2]*F[0::2,1::2]*F[1::2,0::2]*F[1::2,1::2]==-1)
packed=np.packbits(F<0,axis=1,bitorder='little');rows=[int.from_bytes(r.tobytes(),'little') for r in packed]
t=time.monotonic();pairs=0
for i in range(2*N):
 for j in range(i):
  assert (rows[i]^rows[j]).bit_count()==N,(i,j)
  pairs+=1
proof=dict(order=2*N,source_url='https://raw.githubusercontent.com/jeff-kline/hadamard-order-4792/main/evidence/sh598.sp2',source_sha256=hashlib.sha256(raw).hexdigest(),literal_sign_int8_sha256=hashlib.sha256(F.tobytes()).hexdigest(),all_rows_signs=True,consecutive_row_and_column_pairing_verified=True,two_by_two_blocks_checked=N*N,every_block_product=-1,all_distinct_row_pairs_checked=pairs,required_Hamming_distance=N,full_integer_Gram_verified=True,seconds=time.monotonic()-t,scope='Known-order paired1196 control only; noH1436pairingclaim.')
(base/'positive1196-independent-proof.json').write_text(json.dumps(proof,indent=2)+'\n')
np.save(base/'F1196.npy',F)
print(json.dumps(proof,indent=2))
