"""Complete independent literal replay of expanded-D pool enumeration/filters."""
from pathlib import Path
import collections,hashlib,itertools,json,time
import numpy as np
qr7={1,2,4};qr17={pow(2,i,17) for i in range(8)}
def idx(u,v):return 3*(0 if not u else 1 if u in qr7 else 2)+(0 if not v else 1 if v in qr17 else 2)
baseN=[0]*9;embbase=[[0]*9 for _ in range(6)]
for x in range(119):baseN[idx(x%7,x%17)]|=1<<x
for x in range(714):embbase[x%6][idx(x%7,x%17)]|=1<<x

def masks(base):
 out=[0]*512
 for p in range(1,512):bit=p&-p;out[p]=out[p^bit]^base[bit.bit_length()-1]
 return out
Nmask=masks(baseN);embed=[masks(b) for b in embbase];weights=[x.bit_count() for x in baseN]
choice=collections.defaultdict(list)
for p in range(512):choice[sum((1-2*((p>>i)&1))*w for i,w in enumerate(weights))].append(p)
full119=(1<<119)-1;full714=(1<<714)-1
lookup119={(x%7,x%17):x for x in range(119)}
lookup714={(x%6,x%7,x%17):x for x in range(714)}
qcoef=[[1,2,2,1],[1,1,-1,-1],[1,-1,-1,1],[1,-2,2,-1]]
def rotate(mask,s,n,full):return((mask<<s)&full)|(mask>>(n-s))

def key_literal(word):
 pieces=[(word>>(9*q))&511 for q in range(6)];mask=0
 for q,p in enumerate(pieces):mask|=embed[q][p]
 paf=[714-2*(mask^rotate(mask,s,714,full714)).bit_count() for s in range(714)]
 for q in range(6):
  for u in range(7):
   for v in range(17):assert paf[lookup714[q,u,v]]==paf[lookup714[-q%6,u,v]]
 key=[]
 for a in range(4):
  for b in range(2):
   g=[]
   for v in [0,1,3]:g.append(sum(qcoef[a][q]*(paf[lookup714[q,0,v]]+(6 if b==0 else -1)*paf[lookup714[q,1,v]]) for q in range(4)))
   E=8*(2*g[0]-g[1]-g[2]);F=8*(g[1]-g[2])
   if b==0:key.extend([E,F])
   else:key.extend([16*(g[0]+8*g[1]+8*g[2]),E,F])
 return key

def allowed(key):
 for a in range(4):
  k=5*a
  for E,F in [key[k:k+2],(key[k+2],0),key[k+3:k+5]]:
   if E>46016 or(46016-E)**2<17*F*F:return False
 return True

def check(profile):
 desired=[[5,7,9,7,9,7],[7,9,9,9,9,9]][profile]
 folder=Path(f'/tmp/q6-2876-profile{profile}-expandedD')
 pool=np.fromfile(folder/'pool-3.bin',dtype=np.dtype([('word','<u8'),('key','<i4',(20,))]))
 stored={int(r['word']):r['key'].tolist() for r in pool}
 native_even=set(map(int,np.fromfile(folder/'PAF-reflection-D-words.bin',dtype='<u8')))
 allchoices=sorted(set(p for x in desired for p in choice[x]));diff={}
 for p in allchoices:
  for q in allchoices:
   vals=[]
   for v in [0,1,3]:
    a=lookup119[1,v];b=lookup119[3,v]
    vals.append((Nmask[p]^rotate(Nmask[q],b,119,full119)).bit_count()-(Nmask[p]^rotate(Nmask[q],a,119,full119)).bit_count())
   diff[p,q]=vals
 raw=0;evens=set();passed=set();checked=0;started=time.monotonic()
 for ps in itertools.product(*[choice[x] for x in desired]):
  raw+=1;good=True
  for qstep in [1,2]:
   for j in range(3):
    if sum(diff[ps[q],ps[(q+qstep)%6]][j] for q in range(6)):
     good=False;break
   if not good:break
  if not good:continue
  word=sum(p<<(9*q) for q,p in enumerate(ps));evens.add(word)
  key=key_literal(word);checked+=1
  if allowed(key):
   passed.add(word);assert stored[word]==key
 assert evens==native_even and passed==set(stored)
 old=Path('/tmp/q6-2876-preflight/pool-3.bin') if profile==0 else Path('/tmp/q6-2876-profile1-preflight/pool-3.bin')
 oldpool=np.fromfile(old,dtype=np.dtype([('word','<u8'),('key','<i4',(20,))]));oldexpanded=set()
 for r in oldpool:
  oldword=int(r['word']);p=[(oldword>>(9*q))&511 for q in range(4)]
  oldexpanded.add(sum(p[[0,1,2,3,2,1][q]]<<(9*q) for q in range(6)))
 assert oldexpanded<=passed
 return dict(profile=profile,raw_words_checked=raw,exact_PAF_symmetry_passed=len(evens),literal_714_shift_spectrum_checks=checked,
             exact_PSD_passed=len(passed),old_reflected_D_count=len(oldexpanded),new_D_patterns=len(passed-oldexpanded),
             seconds=time.monotonic()-started,pool_sha256=hashlib.sha256((folder/'pool-3.bin').read_bytes()).hexdigest())
if __name__=='__main__':
 rows=[check(1),check(0)]
 out=dict(all_complete_independent_checks_passed=True,cases=rows,scope='Fixed coarse profiles, only D reflection released. No matrix or source found by this replay.')
 Path('/tmp/q6-2876-expandedD-literal-proof.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
