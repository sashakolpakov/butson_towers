from pathlib import Path
import collections,hashlib,itertools,json,struct,time
# Use the independent literal PAF implementation; remove only its PSD-pass
# assertion because this replay deliberately checks rejected candidates.
s=Path('/tmp/replay_q6_2876_profile1_pools.py').read_text().replace('assert E<=46016 and(46016-E)**2>=17*F**2','pass')
ns={};exec(compile(s,'literal_replay','exec'),ns)
weights=[1,8,8,3,24,24,3,24,24];choices=collections.defaultdict(list)
for bits in range(512):choices[sum((1-2*((bits>>i)&1))*w for i,w in enumerate(weights))].append(bits)
rejections=collections.Counter();passed=[];words=[];started=time.monotonic()
for p in itertools.product(*[choices[x] for x in [7,9,9,9]]):
 word=sum(v<<(9*i) for i,v in enumerate(p));words.append(word);key,paf=ns['literal'](word)
 reject=None
 for a in range(4):
  k=5*a
  for label,E,F in [('C7zero-C17nonzero',key[k],key[k+1]),('C7nonzero-C17zero',key[k+2],0),('C7nonzero-C17nonzero',key[k+3],key[k+4])]:
   if E>46016 or(46016-E)**2<17*F*F:reject=(a,label);break
  if reject:break
 if reject:rejections[str(reject)]+=1
 else:passed.append(word)
assert len(words)==2592 and not passed
out=dict(schema='q6-2876-profile1-empty-D-independent-literal-v1',raw_D_words_checked=len(words),
 all_nonzero_and_zero_PAF_shifts_per_word=714,survivors=passed,first_failed_PSD_constraint_counts=dict(rejections),
 raw_words_little_uint64_sha256=hashlib.sha256(b''.join(struct.pack('<Q',x) for x in words)).hexdigest(),
 seconds=time.monotonic()-started,scope='Complete literal integer PAF-derived spectrum exclusion for the fixed D coset profile[7,9,9,9]. No other source models excluded.')
Path('/tmp/q6-2876-profile1-emptyD-literal-proof.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
