"""Independent literal finite-field checks of dedup examples and coupled actions.
No core or matrix existence claim. Does not import a native search engine.
"""
from pathlib import Path
from itertools import product
import json,ast,hashlib,random,time,subprocess
import numpy as np

# Reuse only the independently written finite-field class, not Fourier keys.
src=Path('/tmp/q6-fourier-review/check_fourier_keys.py').read_text();tree=ast.parse(src)
node=next(n for n in tree.body if isinstance(n,ast.ClassDef)and n.name=='Field')
exec(compile(ast.Module(body=[node],type_ignores=[]),'<independent-finite-field>','exec'))

def expand(p,r,word):
 F,R=Field(p),Field(r);ws=[(word>>(9*q))&511 for q in range(6)]
 row=np.array([[[1-2*((ws[q]>>(3*F.classes[a]+R.classes[b]))&1)for b in range(r)]for a in range(p)]for q in range(6)],dtype=np.int64)
 return F,R,row

def corr(F,R,row):
 return np.array([int((row*row[np.ix_((np.arange(6)+q)%6,F.add[a],R.add[b])]).sum())for q,a,b in product(range(6),range(F.q),range(R.q))],dtype=np.int64)

def swap(word,mode):
 out=0
 for i,j in product(range(3),repeat=2):
  a=3-i if i and mode in ('P','B')else i;b=3-j if j and mode in ('S','B')else j
  out|=((word>>(3*a+b))&1)<<(3*i+j)
 return out

start=time.monotonic();root=Path('/tmp/q6-targeted-search');examples=[]
for folder,p,r in [(root/'control-dedup',7,17)]+[(d,json.loads((d/'result.json').read_text())['p'],json.loads((d/'result.json').read_text())['r'])for d in root.glob('dedup-multiple-H*')]:
 rows=[json.loads(line)for line in(folder/'duplicate-examples.jsonl').read_text().splitlines()][:2]
 for e in rows:
  F,R,a=expand(p,r,e['first_word']);_,_,b=expand(p,r,e['second_word'])
  ca,cb=corr(F,R,a),corr(F,R,b);assert np.array_equal(ca,cb)
  assert np.array_equal(a.sum(axis=(1,2)),b.sum(axis=(1,2)))
  examples.append(dict(p=p,r=r,pool=e['pool'],first_word=e['first_word'],second_word=e['second_word'],
   all_literal_PAF_shifts_equal=True,shifts=6*p*r,coarse_row_equal=True,
   distinct_literal_rows=not np.array_equal(a,b),PAF_sha256=hashlib.sha256(ca.tobytes()).hexdigest()))


# Explicit free-Q homometric fixtures also exercise the native full key.
# Full group inversion preserves every PAF and fixes a constant coarse row.
free_examples=[];rng=random.Random(2026112902)
for p,r in ((7,17),(11,9),(11,19)):
 weights=[a*b for a in (1,(p-1)//2,(p-1)//2)for b in (1,(r-1)//2,(r-1)//2)]
 choices=[w for w in range(512)if sum(v*(1-2*((w>>j)&1))for j,v in enumerate(weights))==1]
 ws=[rng.choice(choices)for q in range(6)]
 mode='B'if p%4==3 and r%4==3 else'P'if p%4==3 else'S'
 reversed_words=[swap(ws[-q%6],mode)for q in range(6)]
 word1=sum(w<<(9*q)for q,w in enumerate(ws));word2=sum(w<<(9*q)for q,w in enumerate(reversed_words))
 F,R,a=expand(p,r,word1);_,_,b=expand(p,r,word2)
 ca,cb=corr(F,R,a),corr(F,R,b);assert np.array_equal(ca,cb)and not np.array_equal(a,b)
 stdin='\n'.join(' '.join(map(str,[p,r]+v))for v in (ws,reversed_words))+'\n'
 native=subprocess.check_output(['/tmp/q6-fourier-review/native_full_probe'],input=stdin,text=True)
 lines=[[int(z)for z in line.split()]for line in native.splitlines()]
 assert len(lines)==48
 assert [line[-8:]for line in lines[:24]]==[line[-8:]for line in lines[24:]]
 free_examples.append(dict(p=p,r=r,first_word=word1,second_word=word2,mode='F',coarse_row=[1]*6,
   full_native_norm_keys_equal=True,all_literal_PAF_shifts_equal=True,literal_shifts_checked=6*p*r,
   construction='full group inversion of an independently sampled six-fibre row; diagnostic only'))

rng=random.Random(2026112903);twists=[]
for p,r in ((7,17),(11,9),(11,19)):
 F,R=Field(p),Field(r)
 for mode in ('P','S','B'):
  fixed=[w for w in range(512)if swap(w,mode)==w]
  words=[rng.choice(fixed),rng.randrange(512),rng.randrange(512),rng.choice(fixed),0,0]
  words[4]=swap(words[2],mode);words[5]=swap(words[1],mode)
  word=sum(w<<(9*q)for q,w in enumerate(words));_,_,row=expand(p,r,word)
  hp=F.representatives[2]if mode in ('P','B')else 1
  hr=R.representatives[2]if mode in ('S','B')else 1
  pa=[F.mul(hp,a)for a in range(p)];rb=[R.mul(hr,b)for b in range(r)]
  moved=row[np.ix_((-np.arange(6))%6,pa,rb)]
  assert np.array_equal(row,moved)
  # The invariance is real content: a deliberately damaged paired fibre fails.
  damaged=row.copy();damaged[4,0,0]*=-1
  assert not np.array_equal(damaged,damaged[np.ix_((-np.arange(6))%6,pa,rb)])
  twists.append(dict(p=p,r=r,mode=mode,word=word,actual_nonsquare_multipliers=[hp,hr],literal_generator_invariance=True,
   negative_one_bit_control_rejected=True,positions_checked=6*p*r))
result=dict(success=True,scope=__doc__.strip(),dedup_literal_examples=examples,
 total_dedup_PAF_shifts_checked=sum(x['shifts']for x in examples),free_Q_homometric_fixtures=free_examples,coupled_action_literal_controls=twists,
 checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.monotonic()-start)
(root/'literal-dedup-twist-checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items()if k not in ('dedup_literal_examples','coupled_action_literal_controls')}))
