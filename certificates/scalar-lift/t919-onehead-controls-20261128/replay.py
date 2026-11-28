from pathlib import Path
import argparse
parser=argparse.ArgumentParser();parser.add_argument('--bundle',type=Path,default=Path(__file__).resolve().parent);parser.add_argument('--output',type=Path,default=Path('/tmp/t919-onehead-independent-replay.json'));args=parser.parse_args()
import hashlib,json,random,time
cfg=json.loads((args.bundle/'config919.json').read_text());d=cfg['field_degree'];Q=1<<d;poly=cfg['field_modulus'];cols=cfg['inverse_columns'];lowmask=sum(1<<(2*i) for i in range(2*d));wanted=lowmask^1

def mul(a,b):
 z=0
 while b:
  if b&1:z^=a
  a<<=1;b>>=1
  if a&Q:a^=poly
 return z

def inv(a):
 if not a:raise ZeroDivisionError
 z=1;e=Q-2
 while e:
  if e&1:z=mul(z,a)
  a=mul(a,a);e>>=1
 return z

def lin(v):
 z=0
 while v:
  b=v&-v;z^=cols[b.bit_length()-1];v^=b
 return z

def affine(p,q):
 if p:
  ip=inv(p);slope=mul(q,ip)
  const=lin(p|(q<<d)|(ip<<(3*d)))
  delta=[lin((1<<(2*d+j))|(mul(slope,1<<j)<<(3*d))) for j in range(d)]
 else:
  const=lin((q<<d)|(inv(q)<<(2*d)))
  delta=[cols[3*d+j] for j in range(d)]
 a=sum((v&1)<<i for i,v in enumerate(delta));b=sum(((v>>1)&1)<<i for i,v in enumerate(delta))
 rank=bool(a)+bool(b and b!=a)
 rhs=const&3
 consistent=(not a and not(rhs&1) or a) and (not b and not(rhs&2) or b) and (a!=b or (rhs&1)==(rhs>>1))
 return const,delta,rank,bool(consistent)

def allw(p,q):
 const,delta,rank,consistent=affine(p,q);color=const;out=[]
 for count in range(Q):
  if count:color^=delta[(count&-count).bit_length()-1]
  if ((color|(color>>1))&lowmask)==wanted:
   out.append({'w':count^(count>>1),'color_bits':color})
 return {'p_field':p,'q_field':q,'first_color_rank':rank,'first_color_consistent':consistent,'first_color_affine_cardinality':(1<<(d-rank)) if consistent else 0,'onehead_axes':out,'all_w_checked':Q}

started=time.monotonic();rows=[]
for p,q in [(0,1),(1,0),(1,1),(1,2),(2,1),(127,271),(631,919),(12345,54321)]:
 r=allw(p,q);rows.append(r);print(p,q,'rank',r['first_color_rank'],'axes',len(r['onehead_axes']),flush=True)
args.output.write_text(json.dumps({'config_sha256':hashlib.sha256((args.bundle/'config919.json').read_bytes()).hexdigest(),'rows':rows,'seconds':time.monotonic()-started},indent=2)+'\n')

def solve_columns(columns,target):
 n=len(columns);eq=[sum(((columns[j]>>i)&1)<<j for j in range(n))|(((target>>i)&1)<<n) for i in range(n)];piv=[]
 for j in range(n):
  k=len(piv);at=next((i for i in range(k,n) if (eq[i]>>j)&1),None)
  if at is None:continue
  eq[k],eq[at]=eq[at],eq[k]
  for i in range(n):
   if i!=k and (eq[i]>>j)&1:eq[i]^=eq[k]
  piv.append(j)
 if any(not(e&(Q-1)) and(e>>n)&1 for e in eq):return []
 part=sum(((eq[i]>>n)&1)<<j for i,j in enumerate(piv));bas=[]
 for j in range(n):
  if j not in piv:bas.append((1<<j)^sum(((eq[i]>>j)&1)<<p for i,p in enumerate(piv)))
 assert len(bas)<=10
 sols=[part]
 for v in bas:sols += [x^v for x in sols]
 return sols

def rowmasks(s):
 _,delta,_,_=affine(1,s)
 return [sum(((v>>k)&1)<<i for i,v in enumerate(delta)) for k in [0,1]]
a0,b0=rowmasks(0);ab=[rowmasks(1<<i) for i in range(d)]
slopes=set()
for target,columns in [(a0,[x[0]^a0 for x in ab]),(b0,[x[1]^b0 for x in ab]),(a0^b0,[x[0]^x[1]^a0^b0 for x in ab])]:
 slopes.update(solve_columns(columns,target))
rare=[]
for slope in sorted(slopes):
 for p in [1,2,3]:
  q=mul(p,slope);r=allw(p,q);rare.append(r);print('DEFICIENT',p,q,'rank',r['first_color_rank'],'consistent',r['first_color_consistent'],'axes',len(r['onehead_axes']),flush=True)
result=json.loads(args.output.read_text());result['deficient_slopes']=sorted(slopes);result['deficient_rows']=rare;result['seconds_including_deficient_rows']=time.monotonic()-started
args.output.write_text(json.dumps(result,indent=2)+'\n')

def literal_parity(colors):
 p,m,mu=cfg['p'],cfg['m'],cfg['mu'];used={0};supports=[1,0,0,0];orbit=0
 for x in range(1,p):
  if x in used:continue
  axis=(colors>>(2*orbit))&3;y=x
  for k in range(m):
   assert y not in used;used.add(y)
   c=0 if axis==0 else 1+(axis-1+k)%3
   supports[c]|=1<<y;y=y*mu%p
  assert y==x;orbit+=1
 assert orbit==2*d and len(used)==p
 full=(1<<p)-1
 for shift in range(1,p):
  parity=0
  for mask in supports:
   rotated=((mask<<shift)&full)|(mask>>(p-shift))
   parity^=(mask&rotated).bit_count()&1
  assert parity==0,(colors,shift)
 return True
checked=0
for row in rows+rare:
 for entry in row['onehead_axes']:
  p,q,w=row['p_field'],row['q_field'],entry['w']
  if p:u=w;v=mul(inv(p),1)^mul(mul(q,inv(p)),w)
  else:u=inv(q);v=w
  assert mul(p,v)^mul(q,u)==1
  assert lin(p|(q<<d)|(u<<(2*d))|(v<<(3*d)))==entry['color_bits']
  literal_parity(entry['color_bits']);checked+=1
result=json.loads(args.output.read_text());result['literal_unsigned_all_nonzero_shift_checks']=checked*(cfg['p']-1);result['literal_axis_words_checked']=checked;result['sampler_script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest();result['independence_scope']='Finite all-w enumeration and literal support parity; no native/search modules imported. Config inverse map is retained exact input. First-color rank-deficient slopes recovered by independent binary linear solves.'
args.output.write_text(json.dumps(result,indent=2)+'\n')
print('Literal axis words',checked,'all nonzero shifts checked',checked*(cfg['p']-1))

expected=json.loads((args.bundle/'independent-rows.json').read_text())
actual=json.loads(args.output.read_text())
for key in ['rows','deficient_rows','deficient_slopes','literal_unsigned_all_nonzero_shift_checks','literal_axis_words_checked']:
 assert actual[key]==expected[key],key
for path in (args.bundle/'native-pair-controls').glob('pair-*.json'):
 native=json.loads(path.read_text());row=next(r for r in actual['rows']+actual['deficient_rows'] if (r['p_field'],r['q_field'])==(native['p_field'],native['q_field']))
 assert {(x['w'],x['color_bits']) for x in native['points']}=={(x['w'],x['color_bits']) for x in row['onehead_axes']}
 assert native['first_axis_rank']==row['first_color_rank']
 assert native['first_axis_inconsistent']==(not row['first_color_consistent'])
print('Independent complete w sets, literal parity and native points all agree.')
