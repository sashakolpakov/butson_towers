"""Replay only accepted finite compact witnesses, without downloads or dense output."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

def replay(directory,repo):
 directory=Path(directory);repo=Path(repo);sys.path.insert(0,str(repo))
 from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer,turyn_rows
 status=json.loads((directory/'status.json').read_text());rows=[]
 for admitted in status['constructed']:
  p=directory/admitted['proof'];proof=json.loads(p.read_text());payload=p.parent/proof['compact_payload'];assert hashlib.sha256(payload.read_bytes()).hexdigest()==proof['compact_payload_sha256']
  with np.load(payload,allow_pickle=False)as d:F=PairedOD(d['template'],d['WT_rows'],d['row_pairs'],d['column_pairs'])
  field=proof['field_recipe'];W,_=turyn_rows(field['q'],field['primitive_generator'],field['quadratic_field_nonsquare']);assert np.array_equal(F.rows,W)
  assert hashlib.sha256(W.astype(np.int8).tobytes()).hexdigest()==proof['WT_rows_int8_sha256']
  assert F.verify()==proof['paired_input_verification']
  T=PaleyPairedTransfer(F,admitted['q']);assert T.order==proof['order']==admitted['order'];assert T.verify()==proof['transfer_verification']
  rng=np.random.default_rng(1093);coords=np.r_[np.arange(8),8+np.arange(8)*(2*T.n),np.array([T.order-1])];grid=T.entries(coords[:,None],coords[None,:]);ri=rng.integers(T.order,size=10000);ci=rng.integers(T.order,size=10000);values=T.entries(ri,ci)
  assert hashlib.sha256(grid.astype(np.int8).tobytes()+values.astype(np.int8).tobytes()).hexdigest()==proof['entry_replay_sha256']
  rows.append({'order':T.order,'exact_structural_Gram_verified':True,'dense_final_Gram_replayed':False});print(json.dumps(rows[-1]),flush=True)
 assert len(rows)==status['actual_exact_verified_count']
 return rows

if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--directory',type=Path,default=Path(__file__).resolve().parent);ap.add_argument('--repo',type=Path,default=Path.cwd());args=ap.parse_args();replay(args.directory,args.repo)
