"""Check the actual native sparse sampler against a dense reference and finite toys."""
from pathlib import Path
from itertools import product
from collections import Counter
import argparse,hashlib,json,subprocess,tempfile

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--manifest',type=Path,default=Path(__file__).with_name('manifest.json'));p.add_argument('--out',type=Path,default=Path(__file__).with_name('sampler-check.json'));p.add_argument('--compiler',default='c++');a=p.parse_args()
 source=a.source.read_text();snippet=source[source.index('struct Random64 {'):source.index('struct RowState {')]
 native='''#include <algorithm>\n#include <cstdint>\n#include <iostream>\n#include <numeric>\n#include <stdexcept>\n#include <unordered_map>\n#include <vector>\nvoid req(bool x,const char*s){if(!x)throw std::runtime_error(s);}\nuint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}\n'''+snippet+'''
int main(){uint64_t tests=0,draws=0;for(uint64_t n:{1ULL,2ULL,3ULL,7ULL,31ULL,144ULL,512ULL})for(uint64_t seed=0;seed<1024;seed++){
 DistinctSampler s(n,seed);Random64 ref{seed};std::vector<uint64_t>v(n);std::iota(v.begin(),v.end(),0);std::vector<bool>seen(n,false);
 for(uint64_t left=n;left;left--){uint64_t k=ref.bounded(left),expected=v[k];v[k]=v[left-1];uint64_t actual=s.next();req(actual==expected,"dense reference differs");req(actual<n&&!seen[actual],"non-distinct raw draw");seen[actual]=true;draws++;}
 req(s.remaining==0&&s.swaps.empty(),"sampler not fully consumed");tests++;}std::cout<<"{\\"native_complete_populations\\":"<<tests<<",\\"native_distinct_draws\\":"<<draws<<",\\"dense_reference_equal\\":true}";}
'''
 # Correct only the quoted JSON formatting in this test harness.
 native=native.replace('\\"','\\"')
 with tempfile.TemporaryDirectory(prefix='q6-sampler-audit-')as temp:
  folder=Path(temp);cpp=folder/'probe.cpp';exe=folder/'probe';cpp.write_text(native)
  subprocess.run([a.compiler,'-O2','-std=c++17',str(cpp),'-o',str(exe)],check=True)
  native_result=json.loads(subprocess.check_output([str(exe)],text=True))
 # Exhaust all random-position sequences for a six-element toy: 6! paths.
 perms=Counter()
 for positions in product(*(range(n)for n in range(6,0,-1))):
  dense=list(range(6));sparse={};remaining=6;out=[]
  for k in positions:
   last=remaining-1;value=sparse.get(k,k);replacement=sparse.get(last,last)
   if k!=last:sparse[k]=replacement
   sparse.pop(last,None);assert value==dense[k];dense[k]=dense[last];out.append(value);remaining-=1
  perms[tuple(out)]+=1
 assert len(perms)==720 and set(perms.values())=={1}
 # Exhaust a reduced-bit rejection/modulo toy at every nonzero bound.
 rejection_cases=0
 for bits in range(2,11):
  size=1<<bits
  for bound in range(1,size):
   threshold=size%bound;freq=Counter(x%bound for x in range(threshold,size))
   assert len(freq)==bound and len(set(freq.values()))==1;rejection_cases+=1
 # Mixed-radix decoding of all 46,656 words in the actual constant -3 H2396 row.
 manifest=json.loads(a.manifest.read_text());cell=next(c for c in manifest['cells']if c['p']==9 and c['r']==11);choices=cell['word_buckets']['-3'];radices=[len(choices)]*6;population=len(choices)**6;seen=set();marginals=[Counter()for _ in range(6)]
 for index in range(population):
  left=index;decoded=[]
  for q in range(6):decoded.append(choices[left%radices[q]]);left//=radices[q]
  assert left==0
  packed=sum(word<<(9*q)for q,word in enumerate(decoded));assert packed not in seen;seen.add(packed)
  for q,word in enumerate(decoded):
   assert sum(w*(1-2*((word>>j)&1))for j,w in enumerate(cell['orbit_weights']))==-3;marginals[q][word]+=1
 assert all(set(c.values())=={population//len(choices)}and len(c)==len(choices)for c in marginals)
 # Compile the actual inline mixed-radix decoder, not a reimplementation.
 decode_start=source.index('for(int q=0;q<length;q++){const auto&bucket=row.choices[q];')
 decode_end=source.index('Item item;',decode_start)
 decoder=source[decode_start:decode_end]
 decoder_native='''#include <array>\n#include <cstdint>\n#include <iostream>\n#include <stdexcept>\n#include <string>\n#include <vector>\nvoid req(bool x,const char*s){if(!x)throw std::runtime_error(s);}
struct Row{std::array<std::vector<int>,6>choices;};
int main(){Row row;'''+''.join('row.choices['+str(q)+']={'+','.join(map(str,choices))+'};'for q in range(6))+'''std::string modes="F";int i=0,length=6;for(uint64_t index=0;index<46656;index++){uint64_t cursor=index;int words[6]{};'''+decoder+'''uint64_t packed=0;for(int q=0;q<6;q++)packed|=uint64_t(words[q])<<(9*q);std::cout.write((char*)&packed,8);}}'''
 with tempfile.TemporaryDirectory(prefix='q6-decode-audit-')as temp:
  folder=Path(temp);cpp=folder/'probe.cpp';exe=folder/'probe';cpp.write_text(decoder_native)
  subprocess.run([a.compiler,'-O2','-std=c++17',str(cpp),'-o',str(exe)],check=True)
  blob=subprocess.check_output([str(exe)])
 import struct
 actual=[v[0]for v in struct.iter_unpack('<Q',blob)]
 assert len(actual)==population and len(set(actual))==population and set(actual)==seen
 for index,packed in enumerate(actual):
  cursor=index
  for q in range(6):
   assert(packed>>(9*q))&511==choices[cursor%len(choices)];cursor//=len(choices)
 result=dict(success=True,scope='Actual extracted native sampler classes checked against dense Fisher-Yates; exhaustive finite-choice toys and actual-mask mixed-radix domain checked. No distribution claim based on timing or statistical frequencies.',native_sampler_source_sha256=hashlib.sha256(source.encode()).hexdigest(),extracted_sampler_sha256=hashlib.sha256(snippet.encode()).hexdigest(),native=native_result,toy_all720_permutations_exactly_once=True,reduced_bit_rejection_cases=rejection_cases,mixed_radix_actual_row=dict(p=9,r=11,coarse=[-3]*6,radices=radices,population=population,all_packed_words_distinct=True,all_fibre_coarse_sums_correct=True,all_exact_marginals_equal=True),native_mixed_radix_implementation_checked=True,extracted_mixed_radix_decoder_sha256=hashlib.sha256(decoder.encode()).hexdigest())
 a.out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
