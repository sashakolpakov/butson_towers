from pathlib import Path
import hashlib, importlib.util, json, random, signal, subprocess, sys, time, traceback
sys.dont_write_bytecode=True
ROOT=Path('/Users/sasha/butson_towers')
FROZEN=ROOT/'.local/source-campaigns/continuing-20261127-v1/frozen'
OUT=Path('/tmp/hadamard-degree25-nonempty-differential-20261127');OUT.mkdir(exist_ok=True)
started=time.monotonic();report={'schema':'degree25-independent-literal-mod8-differential-v1','complete':False}
def timeout_handler(signum,frame):raise TimeoutError('90-second outer limit')
signal.signal(signal.SIGALRM,timeout_handler);signal.alarm(90)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
try:
 import numpy as np
 spec=importlib.util.spec_from_file_location('frame',ROOT/'experiments/scalar_lift/hadamard_frame_search.py')
 f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
 cfg=json.loads((FROZEN/'config-3.json').read_text());data=f.chart(cfg['p'],cfg['m'],cfg['mu'])
 source=ROOT/'.local/source-campaigns/continuing-20261127-v1/jobs/00000004/result.json'
 sampled=json.loads(source.read_text())['parameter_examples']
 selected=None
 for rowid,row in enumerate(sampled):
  if rowid != 31:continue
  colors=row['color_bits'];axes=[0]+[(colors>>(2*i))&3 for i in range(data['n']-1)]
  if axes[1]!=0:continue
  H=sum(a==0 for a in axes[1:]);T=data['n']-1-H
  if (H-cfg['head_net'])%2 or (T-cfg['tail_net'])%2:continue
  try:system=f.affine_sign_system(axes,data,cfg['head_net'],cfg['tail_net'],int(cfg['fixed_first_head_negative']))
  except ValueError:continue
  d=len(system['basis'])
  if d<=24:selected=rowid,row,axes,system;break
 assert selected is not None,'no bounded first-head affine word among retained examples'
 rowid,row,axes,system=selected;particular=system['particular'];basis=system['basis'];d=len(basis);N=1<<d;L=len(data['shifts'])
 report.update(p=data['p'],m=data['m'],mu=data['mu'],field_degree=cfg['field_degree'],affine_dimension=d,
  affine_signs_compared=N,source_sample_file=str(source),source_sample_index=rowid,source_sample=row,
  nonorigin_head_count=H,head_net=cfg['head_net'],tail_net=cfg['tail_net'],first_head_negative=bool(cfg['fixed_first_head_negative']),
  native_source_sha256=digest(FROZEN/'project/experiments/scalar_lift/hadamard_frame_search.cpp'),
  native_binary_sha256=digest(FROZEN/'engine'))
 def negative_for(z):
  x=particular
  while z:
   bit=z&-z;x^=basis[bit.bit_length()-1];z^=bit
  return x
 calls=0
 def literal_word(z):
  global calls
  negative=negative_for(z)
  b=f.expand([2*a+((negative>>i)&1) for i,a in enumerate(axes)],data)
  correlations=[int(np.sum(b*np.roll(b,-s,axis=1))) for s in data['shifts']]
  assert all(c%4==0 for c in correlations),'affine GF2 basis failed literal mod4'
  calls+=1
  return sum(((c//4)&1)<<ell for ell,c in enumerate(correlations))
 constant=literal_word(0)
 linear=[literal_word(1<<i)^constant for i in range(d)]
 quadratic={(j,i):literal_word((1<<i)|(1<<j))^linear[i]^linear[j]^constant for i in range(d) for j in range(i)}
 # Independent complete truth table: Python big integer Boolean masks, not native Gray recursion.
 # A literal correlation modulo8 divided by4 has Boolean degree<=2: in the Walsh
 # expansion, every term of degree>=3 carries a factor 8. All affine signs satisfy mod4.
 allbits=(1<<N)-1
 variable=[]
 for i in range(d):
  if i<3:
   byte=sum(1<<j for j in range(8) if (j>>i)&1)
   blob=bytes([byte])*(N//8)
  else:
   block=(bytes(1<<(i-3))+b'\xff'*(1<<(i-3)))
   blob=block*(N//(1<<(i+1)))
  variable.append(int.from_bytes(blob,'little'))
 reject=0
 for ell in range(L):
  values=allbits if (constant>>ell)&1 else 0
  for i,c in enumerate(linear):
   if (c>>ell)&1:values^=variable[i]
  for (j,i),c in quadratic.items():
   if (c>>ell)&1:values^=variable[i]&variable[j]
  reject|=values
 roots=allbits^reject;root_parameters=[]
 while roots:
  bit=roots&-roots;root_parameters.append(bit.bit_length()-1);roots^=bit
 expected=sorted(negative_for(z) for z in root_parameters)
 # Additional direct literal checks of the independently reconstructed polynomial.
 checks=random.Random(202611271951)
 for z in [checks.randrange(N) for _ in range(128)]+root_parameters:
  v=constant
  for i,c in enumerate(linear):
   if (z>>i)&1:v^=c
  for (j,i),c in quadratic.items():
   if ((z>>i)&1) and ((z>>j)&1):v^=c
  assert v==literal_word(z),'independent polynomial reconstruction check failed'
 (OUT/'axis.json').write_text(json.dumps(axes)+'\n')
 (OUT/'affine-system.json').write_text(json.dumps({'particular':particular,'basis':basis})+'\n')
 (OUT/'literal-mod8-polynomials.json').write_text(json.dumps({'constant':constant,'linear':linear,'quadratic':[[j,i,c] for (j,i),c in quadratic.items()]})+'\n')
 (OUT/'expected-mod8-negative-masks.json').write_text(json.dumps(expected)+'\n')
 f.write_pool(OUT/'pool.bin',data,[axes],cfg['head_net'],cfg['tail_net'],int(cfg['fixed_first_head_negative']))
 command=[str(FROZEN/'engine'),'lift',str(FROZEN/'table-3.bin'),str(OUT/'pool.bin'),str(OUT/'native.json'),'0','1','1','1']
 native_started=time.monotonic();run=subprocess.run(command,check=True,text=True,capture_output=True,timeout=60)
 native=json.loads((OUT/'native.json').read_text());record=native['patterns'][0]
 got=sorted(record['mod8_negative_masks'])
 report.update(native_command=command,native_seconds=time.monotonic()-native_started,native_stdout=run.stdout.strip(),
  native_status=record['status'],native_nullity=record['nullity'],native_rank=record['rank'],
  expected_mod8_survivors=len(expected),native_mod8_survivors=len(got),
  expected_mod8_negative_masks=expected,native_mod8_negative_masks=got,
  independent_literal_evaluations=calls,additional_literal_checks=128+len(root_parameters),
  independent_construction='Literal expanded integer correlations at 0, every singleton, and every pair of affine parameters; complete Boolean truth table evaluated with Python big-integer masks.',
  sets_equal=got==expected,missing_from_native=sorted(set(expected)-set(got)),added_by_native=sorted(set(got)-set(expected)),
  complete=True)
 assert report['sets_equal'],'native and independent complete mod8 survivor sets differ'
except BaseException as exc:
 report.update(error=f'{type(exc).__name__}: {exc}',traceback=traceback.format_exc())
finally:
 signal.alarm(0)
 report['seconds']=time.monotonic()-started
 for p in OUT.iterdir():
  if p.is_file() and p.name!='report.json':report.setdefault('artifact_sha256',{})[p.name]=digest(p)
 (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps(report),flush=True)
