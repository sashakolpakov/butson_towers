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
struct PairEntry {uint64_t hash;uint32_t c,d;};
struct SampleJoin {
 uint64_t cd_total=0,cd_checked=0,cd_eligible=0,cd_stored=0,ab_total=0,ab_checked=0,ab_eligible=0,hits=0,matches=0;
 bool cd_complete=false,ab_complete=false,reservoir=false;std::string stop;
};
struct Monitor {
 Clock::time_point start=Clock::now(),last=start;std::array<RowState,4>*rows;SampleJoin*join;std::string phase="sampling";uint64_t seed;int p,r;std::array<int,4>permutation{0,1,2,3};std::filesystem::path progress_path;std::array<uint64_t,4>fixed_pool_sizes{};bool use_fixed_pool_sizes=false;
 double elapsed()const{return std::chrono::duration<double>(Clock::now()-start).count();}
 void progress(bool force=false){auto now=Clock::now();if(!force&&std::chrono::duration<double>(now-last).count()<5)return;last=now;std::ostringstream o;o<<"{\"event\":\"progress\",\"phase\":\""<<phase<<"\",\"p\":"<<p<<",\"r\":"<<r<<",\"seed\":"<<seed<<",\"seconds\":"<<elapsed()<<",\"drawn_per_row\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<(*rows)[i].drawn;}o<<"],\"accepted_per_row\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<(*rows)[i].accepted;}o<<"],\"pool_sizes\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<(use_fixed_pool_sizes?fixed_pool_sizes[i]:(*rows)[i].items.size());}o<<"],\"join_pool_permutation\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<permutation[i];}o<<"],\"CD_pairs_checked\":"<<join->cd_checked<<",\"CD_pairs_eligible\":"<<join->cd_eligible<<",\"CD_pairs_stored\":"<<join->cd_stored<<",\"AB_pairs_checked\":"<<join->ab_checked<<",\"exact_matches\":"<<join->matches<<"}\n";std::cout<<o.str()<<std::flush;if(!progress_path.empty()){auto tmp=progress_path;tmp+=".tmp";{std::ofstream f(tmp);f<<o.str();}std::filesystem::rename(tmp,progress_path);}}

};
SampleJoin sampled_join(Model&m,const std::array<std::vector<Item>,4>&p,const std::array<int,4>&perm,const std::string&modes,uint64_t seed,uint64_t cap,int hashbits,double deadline,Monitor&monitor,const std::filesystem::path&out){
 SampleJoin j;*monitor.join=j;monitor.phase="pair_generation";Random64 rng{mix(seed^0x8502275b37d8ULL)};
 j.cd_total=uint64_t(p[2].size())*p[3].size();j.ab_total=uint64_t(p[0].size())*p[1].size();
 std::vector<PairEntry>pairs;pairs.reserve(std::min<uint64_t>(cap,j.cd_total));std::array<std::vector<uint64_t>,4>hashes;
 for(int i=0;i<4;i++)for(const auto&item:p[i])hashes[i].push_back(keyhash(item.key,m.dim,hashbits));
 uint64_t mask=hashbits==64?~0ULL:(1ULL<<hashbits)-1;
 bool budget=false;double pair_deadline=monitor.elapsed()+std::max(0.0,deadline-monitor.elapsed())*0.45;
 for(uint32_t c=0;c<p[2].size()&&!budget;c++)for(uint32_t d=0;d<p[3].size();d++){
  if((j.cd_checked&65535)==0){*monitor.join=j;monitor.progress();if(monitor.elapsed()>pair_deadline){budget=true;break;}}
  j.cd_checked++;if(!m.pairAllowed(p[2][c],p[3][d]))continue;j.cd_eligible++;
  PairEntry item{(hashes[2][c]+hashes[3][d])&mask,c,d};
  if(pairs.size()<cap)pairs.push_back(item);else{j.reservoir=true;uint64_t slot=rng.bounded(j.cd_eligible);if(slot<cap)pairs[slot]=item;}
 }
 j.cd_complete=j.cd_checked==j.cd_total;j.cd_stored=pairs.size();
 size_t buckets=16;while(buckets<std::max<size_t>(16,pairs.size()*2))buckets*=2;
 const uint32_t nil=std::numeric_limits<uint32_t>::max();std::vector<uint32_t>heads(buckets,nil),next(pairs.size(),nil);
 for(uint32_t i=0;i<pairs.size();i++){uint64_t h=mix(pairs[i].hash)&(buckets-1);next[i]=heads[h];heads[h]=i;}
 monitor.phase="matching";*monitor.join=j;monitor.progress(true);std::ofstream witnesses(out);req(bool(witnesses),"cannot write candidates");uint64_t target=keyhash(m.total,m.dim,hashbits);budget=false;
 for(uint32_t a=0;a<p[0].size()&&!budget;a++)for(uint32_t b=0;b<p[1].size();b++){
  if((j.ab_checked&65535)==0){*monitor.join=j;monitor.progress();if(monitor.elapsed()>deadline){budget=true;break;}}
  j.ab_checked++;if(!m.pairAllowed(p[0][a],p[1][b]))continue;j.ab_eligible++;
  uint64_t wanted=(target-hashes[0][a]-hashes[1][b])&mask;
  for(uint32_t z=heads[mix(wanted)&(buckets-1)];z!=nil;z=next[z]){const auto&pair=pairs[z];if(pair.hash!=wanted)continue;j.hits++;bool equal=true;
   for(int k=0;k<m.dim;k++)if(I(p[0][a].key[k])+p[1][b].key[k]+p[2][pair.c].key[k]+p[3][pair.d].key[k]!=m.total[k]){equal=false;break;}
   if(!equal)continue;j.matches++;
   witnesses<<"{\"seed\":"<<seed<<",\"words\":["<<p[0][a].word<<','<<p[1][b].word<<','<<p[2][pair.c].word<<','<<p[3][pair.d].word<<"],\"source_modes\":[";for(int i=0;i<4;i++){if(i)witnesses<<',';witnesses<<'\"'<<modes[perm[i]]<<'\"';}witnesses<<"],\"join_pool_permutation\":[";for(int i=0;i<4;i++){if(i)witnesses<<',';witnesses<<perm[i];}witnesses<<"],\"key_match_only\":true,\"whole_model_complete\":false}\n";witnesses.flush();
   std::cout<<"{\"event\":\"candidate\",\"seed\":"<<seed<<",\"exact_matches\":"<<j.matches<<",\"path\":\""<<out.string()<<"\"}"<<std::endl;
  }
 }
 j.ab_complete=j.ab_checked==j.ab_total;j.stop=(!j.ab_complete?"matching_budget":!j.cd_complete?"pair_generation_budget":j.reservoir?"sampled_pair_reservoir":"sampled_pools_join_exhausted");*monitor.join=j;return j;
}

template<class T>void array_json(std::ostream&o,const T&v){o<<'[';bool first=true;for(const auto&x:v){if(!first)o<<',';first=false;o<<x;}o<<']';}
int run(int argc,char**argv){
 req(argc==11||argc==12,"usage: continuous P R MODES PROFILE_TEXT OUTDIR SEED SECONDS POOLCAP DRAW_CAP_PER_ROW STORED_PAIR_CAP [HASHBITS]");
 int p=std::stoi(argv[1]),r=std::stoi(argv[2]);std::string modes=argv[3];req(modes.size()==4,"four row modes required");for(char c:modes)req(c=='F'||c=='R',"row mode must be F or R");req(std::count(modes.begin(),modes.end(),'F')>=3,"continuous worker requires at least three free Q rows");
 uint64_t seed=std::stoull(argv[6]),poolcap=std::stoull(argv[8]),drawcap=std::stoull(argv[9]),paircap=std::stoull(argv[10]);double seconds=std::stod(argv[7]);int hashbits=argc==12?std::stoi(argv[11]):64;
 req(seconds>0&&poolcap>0&&poolcap<=10000&&drawcap>0&&drawcap<=2000000&&paircap>0&&paircap<=4000000&&hashbits>=1&&hashbits<=64,"unsafe resource parameters");
 Model model(p,r,false);std::filesystem::path out=argv[5];std::filesystem::create_directories(out);int profile[4][6];std::ifstream input(argv[4]);for(auto&row:profile)for(int&x:row)input>>x;req(bool(input),"invalid coarse input");
 for(int q=0;q<6;q++){I sum=0;for(auto&row:profile)for(int k=0;k<6;k++)sum+=I(row[k])*row[(k+q)%6];req(sum==4LL*p*r+(q==0?20:0),"coarse autocorrelation fails source target");}
 std::array<RowState,4>rows;SampleJoin result;Monitor monitor;monitor.rows=&rows;monitor.join=&result;monitor.p=p;monitor.r=r;monitor.seed=seed;monitor.progress_path=out/"progress.json";
 for(int i=0;i<4;i++){
  if(modes[i]=='R')req(profile[i][4]==profile[i][2]&&profile[i][5]==profile[i][1],"R row coarse profile is not inversion-fixed");int length=modes[i]=='F'?6:4;
  for(int q=0;q<length;q++){rows[i].choices[q]=model.choice[profile[i][q]];req(rows[i].raw<=UINT64_MAX/std::max<size_t>(1,rows[i].choices[q].size()),"raw population overflow");rows[i].raw*=rows[i].choices[q].size();}
  rows[i].sampler=std::make_unique<DistinctSampler>(rows[i].raw,mix(seed+0x1f123bb5ULL*(i+1)));rows[i].items.reserve(poolcap);rows[i].indices.reserve(poolcap);
  rows[i].done=rows[i].raw==0;
 }
 monitor.progress(true);double generation_deadline=seconds*0.6;bool all_done=false;
 while(monitor.elapsed()<generation_deadline&&!all_done){all_done=true;
  for(int i=0;i<4;i++){
   auto&row=rows[i];if(row.done)continue;all_done=false;int length=modes[i]=='F'?6:4;
   for(int chunk=0;chunk<2048&&!row.done;chunk++){
    if(row.drawn>=drawcap||row.items.size()>=poolcap||row.sampler->remaining==0){row.done=true;break;}
    uint64_t index=row.sampler->next(),cursor=index;row.drawn++;row.fingerprint=mix(row.fingerprint^index);int words[6]{};
    for(int q=0;q<length;q++){const auto&bucket=row.choices[q];words[q]=bucket[cursor%bucket.size()];cursor/=bucket.size();}req(cursor==0,"mixed radix decode overflow");if(modes[i]=='R'){words[4]=words[2];words[5]=words[1];}
    Item item;for(int q=0;q<6;q++)item.word|=uint64_t(words[q])<<(9*q);
    if(model.spectrum(words,item.key,modes[i]=='F')){row.accepted++;retain(row,item,index,model.dim);}
    if((row.drawn&255)==0&&monitor.elapsed()>=generation_deadline)break;
   }
   monitor.progress();if(monitor.elapsed()>=generation_deadline)break;
  }
 }
 bool empty_complete=false,any_empty=false;std::array<bool,4>raw_complete{};for(int i=0;i<4;i++){raw_complete[i]=rows[i].drawn==rows[i].raw;empty_complete|=raw_complete[i]&&rows[i].items.empty();any_empty|=rows[i].items.empty();rows[i].sampler.reset();rows[i].seen.clear();rows[i].seen.rehash(0);}
 std::array<int,4>perm{0,1,2,3};if(!any_empty){uint64_t best=UINT64_MAX;for(int c=0;c<4;c++)for(int d=c+1;d<4;d++){uint64_t n=uint64_t(rows[c].items.size())*rows[d].items.size();if(n>=best)continue;best=n;int k=0;for(int i=0;i<4;i++)if(i!=c&&i!=d)perm[k++]=i;perm[2]=c;perm[3]=d;}}
 monitor.permutation=perm;for(int i=0;i<4;i++)monitor.fixed_pool_sizes[i]=rows[i].items.size();monitor.use_fixed_pool_sizes=true;monitor.progress(true);
 const char*pool_log_env=std::getenv("HADAMARD_SAMPLE_POOL_LOG");bool log_pools=!pool_log_env||std::string(pool_log_env)!="0";
 if(log_pools){std::ofstream samples(out/"sampled-pools.jsonl");for(int i=0;i<4;i++)for(size_t j=0;j<rows[i].items.size();j++){auto&item=rows[i].items[j];samples<<"{\"pool\":"<<i<<",\"mode\":\""<<modes[i]<<"\",\"raw_index\":"<<rows[i].indices[j]<<",\"word\":"<<item.word<<",\"key\":[";for(int k=0;k<model.dim;k++){if(k)samples<<',';samples<<item.key[k];}samples<<"]}\n";}}
 if(any_empty){result.stop=empty_complete?"empty_complete_row":"sampled_empty_row";std::ofstream(out/"matches.jsonl");}
 else if(monitor.elapsed()>=seconds){result.stop="generation_budget";std::ofstream(out/"matches.jsonl");}
 else{std::array<std::vector<Item>,4>pools;for(int i=0;i<4;i++)pools[i]=std::move(rows[perm[i]].items);result=sampled_join(model,pools,perm,modes,seed,paircap,hashbits,seconds,monitor,out/"matches.jsonl");for(int i=0;i<4;i++)rows[perm[i]].items=std::move(pools[i]);}
 monitor.phase="finished";monitor.progress(true);std::ofstream f(out/"result.json");
 f<<"{\"sample_pool_logging\":"<<(log_pools?"true":"false")<<",\"p\":"<<p<<",\"r\":"<<r<<",\"order\":"<<model.n<<",\"seed\":"<<seed<<",\"modes\":\""<<modes<<"\",\"sampled\":true,\"whole_model_complete\":false,\"cell_exhausted\":false,\"empty_complete_row_excludes_model\":"<<(empty_complete?"true":"false")<<",\"sampling_method\":\"uniform online sparse Fisher-Yates without replacement within each row and batch\",\"raw_population_per_row\":[";
 for(int i=0;i<4;i++){if(i)f<<',';f<<rows[i].raw;}f<<"],\"drawn_per_row\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<rows[i].drawn;}f<<"],\"accepted_per_row\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<rows[i].accepted;}f<<"],\"pool_sizes\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<rows[i].items.size();}f<<"],\"raw_index_fingerprint_per_row\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<rows[i].fingerprint;}f<<"],\"raw_population_fully_sampled_per_row\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<(raw_complete[i]?"true":"false");}
 f<<"],\"join_pool_permutation\":";array_json(f,perm);f<<",\"key_dimensions\":"<<model.dim<<",\"CD_pairs_total\":"<<result.cd_total<<",\"CD_pairs_checked\":"<<result.cd_checked<<",\"CD_pairs_eligible\":"<<result.cd_eligible<<",\"CD_pairs_stored\":"<<result.cd_stored<<",\"CD_pair_reservoir_sampled\":"<<(result.reservoir?"true":"false")<<",\"CD_generation_complete\":"<<(result.cd_complete?"true":"false")<<",\"AB_pairs_total\":"<<result.ab_total<<",\"AB_pairs_checked\":"<<result.ab_checked<<",\"AB_pairs_eligible\":"<<result.ab_eligible<<",\"AB_matching_complete\":"<<(result.ab_complete?"true":"false")<<",\"coordinate_hash_hits\":"<<result.hits<<",\"exact_matches\":"<<result.matches<<",\"stop\":\""<<result.stop<<"\",\"seconds\":"<<monitor.elapsed()<<",\"pool_cap\":"<<poolcap<<",\"draw_cap_per_row\":"<<drawcap<<",\"stored_pair_cap\":"<<paircap<<",\"hash_bits\":"<<hashbits<<",\"new_matrix_claimed\":false}\n";
 return 0;
}
#ifndef CONTINUOUS_NO_MAIN
int main(int argc,char**argv){try{return run(argc,argv);}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
#endif
