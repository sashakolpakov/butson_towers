"""Continue exact compact verification after every success, under a CPU cap."""
from pathlib import Path
import datetime,hashlib,json,time,sys,signal
import numpy as np
ROOT=Path(__file__).resolve().parent
REPO=Path('/Users/sasha/butson_towers');sys.path.insert(0,str(REPO))
from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer,turyn_rows

class CPUBudgetExceeded(Exception):pass

def budget_exceeded(sig,frame):raise CPUBudgetExceeded('58 CPU-second pilot cap reached')

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--resume',action='store_true');ap.add_argument('--cpu-budget',type=float,default=58);args=ap.parse_args()
 started=time.monotonic();cpu_started=time.process_time();signal.signal(signal.SIGPROF,budget_exceeded);signal.setitimer(signal.ITIMER_PROF,args.cpu_budget)
 result=json.loads((ROOT/('status.json'if args.resume else'preflight.json')).read_text())
 prior_cpu=float(result.get('cpu_seconds',0))if args.resume else 0
 if args.resume and 'batches'not in result:result['batches']=[{'batch':1,'cpu_seconds':result['cpu_seconds'],'wall_seconds':result['wall_seconds'],'accepted_orders':[x['order']for x in result['constructed']],'interrupted_order':result.get('unfinished_order'),'budget_stop_reason':result.get('budget_stop_reason')}]
 result.setdefault('constructed',[]);result.update(status='running',deferred=[],continue_after_source=True)
 result.pop('unfinished_order',None);result.pop('budget_stop_reason',None);batch_done=[]
 out=ROOT/'evidence';out.mkdir(exist_ok=True)
 with np.load(REPO/'certificates/scalar-lift/paired-od-pilot-20261128/compact/H26968-compact.npz',allow_pickle=False)as fixed:
  L=fixed['template'];rp=fixed['row_pairs'];cp=fixed['column_pairs']
 sourcefiles=list(Path('/tmp/paired-priority-update-hexagon/sources').rglob('*.tex'))
 from re import finditer,escape
 already={r['order']for r in result['constructed']}
 targets=[r for r in result['cohort']if r['state']=='candidate after sufficient gates'and r['order']not in already]
 checks=json.loads((ROOT/'additional-primary-checks.json').read_text())['orders']if args.resume else[]
 for row in targets:
  hits=[]
  for file in sourcefiles:
   text=file.read_text(errors='replace');pattern=r'(?<!\d)'+r'(?:\s|\\[,!; ]|[{},])*'.join(map(escape,str(row['order'])))+r'(?!\d)'
   hits.extend({'source':str(file),'offset':x.start()}for x in finditer(pattern,text))
  assert not hits,(row['order'],hits)
  checks=[x for x in checks if x['order']!=row['order']]
  checks.append({'order':row['order'],'Hexagon_TeX_files_checked':len(sourcefiles),'literal_or_grouped_hits':hits,'Alpoge_closure':'Target odd part is prime and absent from the twelve supplied source odd parts; ordinary doubling, Kronecker and Agaian operations cannot eliminate their odd prime factors.','positive_gates_applied':'See full cohort preflight including CGP, Miyamoto, Agaian, Kline12/52 with actual retained/Turyn/Spence inputs, and Pender lead.'})
 (ROOT/'additional-primary-checks.json').write_text(json.dumps({'checked_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'orders':checks,'global_priority_guaranteed':False},indent=2)+'\n')
 current=None
 try:
  for row in targets:
   current=row;t=time.monotonic();tcpu=time.process_time();n=row['order'];r=row['r'];w=row['w'];q=row['q']
   W,field=turyn_rows(r,row['primitive_generator'],row['nonsquare']);F=PairedOD(L,W,rp,cp);fp=F.verify();T=PaleyPairedTransfer(F,q);tp=T.verify();assert T.order==n
   rng=np.random.default_rng(1093);coords=np.r_[np.arange(8),8+np.arange(8)*(2*T.n),np.array([n-1])];grid=T.entries(coords[:,None],coords[None,:]);ri=rng.integers(n,size=10000);ci=rng.integers(n,size=10000);values=T.entries(ri,ci)
   sample=np.arange(10)*w;dets=F.entries(2*sample[:,None],2*sample[None,:])*F.entries(2*sample[:,None]+1,2*sample[None,:]+1);defects=np.argwhere(dets!=dets[:,0,None]*dets[0,None,:]*dets[0,0]);cycle=None
   if len(defects):
    a,b=map(int,defects[0]);cycle={'row_pair_indices':[0,int(sample[a])],'column_pair_indices':[0,int(sample[b])],'determinant_half_signs':dets[np.ix_([0,a],[0,b])].tolist()}
   name=f'H{n}-compact';payload=out/f'{name}.npz';np.savez_compressed(payload,template=L,WT_rows=W,row_pairs=rp,column_pairs=cp)
   proof={'schema':'paired-OD-Paley-compact-certificate-v1','order':n,'paired_input_order':F.order,'input_width':w,'field_recipe':field,'WT_rows_int8_sha256':hashlib.sha256(W.astype(np.int8).tobytes()).hexdigest(),'independent_literal_WT_match':False,'paired_input_verification':fp,'transfer_verification':tp,'determinant_sign_nonrankone_witness':cycle,'entry_replay_count':int(grid.size+len(values)),'entry_replay_sha256':hashlib.sha256(grid.astype(np.int8).tobytes()+values.astype(np.int8).tobytes()).hexdigest(),'compact_payload':payload.name,'compact_payload_sha256':hashlib.sha256(payload.read_bytes()).hexdigest(),'final_dense_entries_allocated':False,'final_dense_Gram_replayed':False,'novelty_status':"new to the best of the author's knowledge after dated scoped primary checks; no exhaustive priority guarantee",'literature_audit':'../additional-primary-checks.json','seconds':time.monotonic()-t,'cpu_seconds':time.process_time()-tcpu}
   (out/f'{name}.json').write_text(json.dumps(proof,indent=2)+'\n');batch_done.append(n);result['constructed'].append({**row,'proof':f'evidence/{name}.json','seconds':proof['seconds'],'cpu_seconds':proof['cpu_seconds']})
   result['cpu_seconds']=prior_cpu+time.process_time()-cpu_started;result['wall_seconds']=time.monotonic()-started;(ROOT/'status.json').write_text(json.dumps(result,indent=2)+'\n')
   print(json.dumps({'order':n,'status':'compact exact identities passed','cpu_seconds':round(result['cpu_seconds'],3),'r':r,'w':w,'q':q}),flush=True)
 except CPUBudgetExceeded as e:
  result['budget_stop_reason']=str(e)
  result['unfinished_order']=current['order']if current else None
 finally:
  signal.setitimer(signal.ITIMER_PROF,0)
  done={r['order']for r in result['constructed']};result['deferred']=[r for r in result['cohort']if r['state']=='candidate after sufficient gates'and r['order']not in done];result.setdefault('batches',[]).append({'batch':len(result.get('batches',[]))+1,'cpu_seconds':time.process_time()-cpu_started,'wall_seconds':time.monotonic()-started,'accepted_orders':batch_done,'cpu_timer_seconds':args.cpu_budget,'interrupted_order':result.get('unfinished_order')});result['status']='complete finite cohort'if not result['deferred']else'bounded pilot; remaining candidates deferred';result['cpu_seconds']=prior_cpu+time.process_time()-cpu_started;result['wall_seconds']=time.monotonic()-started;result['actual_exact_verified_count']=len(done);result['new_Lean_claimed']=False
  (ROOT/'status.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':result['status'],'verified_orders':sorted(done),'deferred_orders':[r['order']for r in result['deferred']],'cpu_seconds':result['cpu_seconds']}),flush=True)
