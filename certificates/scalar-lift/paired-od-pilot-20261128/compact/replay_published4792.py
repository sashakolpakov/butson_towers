from pathlib import Path
import sys,hashlib,json,gzip,time
import numpy as np
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P))
from experiments.scalar_lift.paired_od import PairedOD,LiteralPaired,PaleyPairedTransfer,turyn_rows
E=P/'evidence';E.mkdir(exist_ok=True)
BASE=Path('/tmp/universal-paired-OD');PRIMARY=Path('/tmp/paired-hadamard-primary')

def fullgram(H):
 n=len(H)
 packed=np.packbits(H<0,axis=1);words=[int.from_bytes(r.tobytes(),'little') for r in packed]
 count=0
 for i in range(n):
  for j in range(i):assert (words[i]^words[j]).bit_count()==n//2;count+=1
 return count

def controls():
 started=time.monotonic();S=np.ones((3,3),dtype=np.int64);B=2*np.eye(3,dtype=np.int64)-S
 data=json.loads((BASE/'control12.json').read_text());F=PairedOD(np.load(BASE/'OD12.npy'),np.array([S[0],B[0],B[0],B[0]]),data['row_pairs'],data['column_pairs']);fp=F.verify()
 T=PaleyPairedTransfer(F,19);tp=T.verify();H=T.dense();pairs=fullgram(H)
 # Independent known4792 bytes; arbitrary-entry generator reconstructs every byte.
 positive=PaleyPairedTransfer(LiteralPaired(np.load(PRIMARY/'F1196.npy')),599);proof=positive.verify();known=positive.dense()
 expected=gzip.decompress((PRIMARY/'4792/evidence/H4792.packed.gz').read_bytes());assert np.packbits(known<0,axis=1).tobytes()==expected
 knownpairs=fullgram(known)
 result=dict(small_order=len(H),small_Gram_pairs_checked=pairs,small_input_proof=fp,small_transfer_proof=tp,known_order=len(known),known_exact_bytes_match_published_4792=True,known_Gram_pairs_checked=knownpairs,known_transfer_proof=proof,seconds=time.monotonic()-started)
 (E/'positive-controls.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':controls()
