// Seeded stochastic enlargement of previously bounded source charts.
// The included audited Fourier Model is unchanged. All arithmetic gates are exact.
#define main audited_bounded_search_main
#include "audited_search_full.cpp"
#undef main
#include <limits>
#include <cstdlib>
#include <memory>
#include <numeric>
#include <sstream>

struct Random64 {
 uint64_t state;
 uint64_t next(){state+=0x9e3779b97f4a7c15ULL;return mix(state);}
 uint64_t bounded(uint64_t n){req(n>0,"zero random bound");uint64_t threshold=uint64_t(-n)%n;for(;;){uint64_t x=next();if(x>=threshold)return x%n;}}
};
// Online Fisher-Yates: every next raw index is uniform on the unsampled indices.
struct DistinctSampler {
 uint64_t population,remaining;Random64 rng;std::unordered_map<uint64_t,uint64_t>swaps;
 DistinctSampler(uint64_t n,uint64_t seed):population(n),remaining(n),rng{seed}{}
 uint64_t at(uint64_t k){auto i=swaps.find(k);return i==swaps.end()?k:i->second;}
 uint64_t next(){req(remaining>0,"raw population exhausted");uint64_t k=rng.bounded(remaining),last=remaining-1,value=at(k),replacement=at(last);if(k!=last)swaps[k]=replacement;swaps.erase(last);remaining--;return value;}
};
struct RowState {
 std::vector<Item>items;std::vector<uint64_t>indices;
 std::unordered_map<uint64_t,std::vector<uint32_t>>seen;
 std::unique_ptr<DistinctSampler>sampler;
 uint64_t raw=1,drawn=0,accepted=0,fingerprint=0;
 std::array<std::vector<int>,6>choices;bool done=false;
};
uint64_t keyhash(const Key&key,int dim,int bits=64){uint64_t h=0;for(int k=0;k<dim;k++)h+=uint64_t(int64_t(key[k]))*mix(202611290000ULL+k);return bits==64?h:h&((1ULL<<bits)-1);}
bool retain(RowState&row,const Item&item,uint64_t index,int dim){uint64_t h=keyhash(item.key,dim);auto&bucket=row.seen[h];for(auto j:bucket)if(row.items[j].key==item.key)return false;bucket.push_back(row.items.size());row.items.push_back(item);row.indices.push_back(index);return true;}

#include <set>
int main(){
 uint64_t small=0,large=0;
 for(uint64_t n=0;n<=128;n++)for(uint64_t seed=0;seed<16;seed++){
  DistinctSampler s(n,seed);std::set<uint64_t>seen;
  for(uint64_t i=0;i<n;i++){auto x=s.next();req(x<n&&seen.insert(x).second,"repeat or out of range");small++;}
  req(s.remaining==0&&seen.size()==n,"small sampler missing values");
  bool threw=false;try{s.next();}catch(const std::runtime_error&){threw=true;}req(threw,"exhausted sampler did not reject");
 }
 for(uint64_t n:{1000003ULL,(1ULL<<54)-1,(1ULL<<54)})for(uint64_t seed:{0ULL,1ULL,12345678ULL}){
  DistinctSampler s(n,seed),same(n,seed);std::set<uint64_t>seen;
  for(int i=0;i<10000;i++){auto x=s.next();req(x==same.next()&&x<n&&seen.insert(x).second,"large sampler repeat/repro failure");large++;}
 }
 uint64_t radix[]={3,5,7,11,13,17},population=1;for(auto b:radix)population*=b;
 DistinctSampler s(population,20261129);for(int i=0;i<10000;i++){
  auto x=s.next(),cursor=x;uint64_t recovered=0,mult=1;
  for(auto b:radix){auto digit=cursor%b;cursor/=b;recovered+=digit*mult;mult*=b;}
  req(!cursor&&x==recovered,"mixed radix mismatch");
 }
 RowState row;Item a,b,c;a.word=1;b.word=2;c.word=3;c.key[0]=1;
 req(retain(row,a,17,26),"first key missing");req(!retain(row,b,18,26),"PSD duplicate retained");req(retain(row,c,19,26)&&row.items.size()==2,"distinct key lost");
 std::cout<<"{\"success\":true,\"small_population_draws\":"<<small<<",\"large_population_draws\":"<<large<<",\"mixed_radix_roundtrips\":10000,\"same_seed_reproducible\":true,\"exact_key_dedup_control\":true}\n";
}
