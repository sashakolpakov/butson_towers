// Exact expanded-CD finite-pool matching. Hashes index every collision chain;
// all20 average-spectral coordinates are checked before emitting a candidate.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Clock=std::chrono::steady_clock;
struct Item{uint64_t word;std::array<int32_t,20>key;std::array<int16_t,6>odd{};};
struct Entry{uint64_t hash;uint32_t c,d;int32_t next;};
using Odd=std::array<int32_t,6>;
static constexpr uint64_t MEMORY=512ULL*1024*1024;
uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
void require(bool x,const char*s){if(!x)throw std::runtime_error(s);}
uint64_t recordCount(const std::filesystem::path&p,int bytes){auto size=std::filesystem::file_size(p);require(size%bytes==0,"bad pool record size");require(size/bytes<4000000,"pool exceeds bounded item cap");return size/bytes;}
std::vector<Item>load(const std::filesystem::path&p,uint64_t count,bool expanded){
 std::ifstream f(p,std::ios::binary);require(bool(f),"cannot read pool");std::vector<Item>out(count);
 for(auto&x:out){f.read(reinterpret_cast<char*>(&x.word),8);f.read(reinterpret_cast<char*>(x.key.data()),80);if(expanded)f.read(reinterpret_cast<char*>(x.odd.data()),12);}require(bool(f),"truncated pool");return out;
}
Odd oddKey(const Item&x,int sign=1){Odd o;for(int k=0;k<6;k++)o[k]=sign*int32_t(x.odd[k]);return o;}
bool nonzeroOdd(const Item&x){for(int16_t v:x.odd)if(v)return true;return false;}
bool allowed(int64_t e,int64_t f){int64_t d=46016-e;if(d<0)return false;__int128 ff=f;return 17*ff*ff<=__int128(d)*d;}
bool pairAllowed(const Item&a,const Item&b){
 for(int k=0;k<20;k+=5){
  if(!allowed(int64_t(a.key[k])+b.key[k],int64_t(a.key[k+1])+b.key[k+1]))return false;
  if(int64_t(a.key[k+2])+b.key[k+2]>46016)return false;
  if(!allowed(int64_t(a.key[k+3])+b.key[k+3],int64_t(a.key[k+4])+b.key[k+4]))return false;
 }return true;
}
int main(int argc,char**argv){try{
 require(argc==5||argc==6,"usage: q6_mitm_cd POOLDIR OUTDIR SECONDS START [HASHBITS]");
 uint16_t endian=1;require(*reinterpret_cast<unsigned char*>(&endian)==1,"little-endian host required for raw pool records");
 auto startTime=Clock::now();std::filesystem::path input=argv[1],out=argv[2];std::filesystem::create_directories(out);
 double seconds=std::stod(argv[3]);require(std::isfinite(seconds)&&seconds>0,"finite positive budget required");
 uint64_t cursor=std::stoull(argv[4]);int hb=argc==6?std::stoi(argv[5]):64;require(hb>0&&hb<=64,"bad hash bits");uint64_t hmask=hb==64?~0ULL:((1ULL<<hb)-1);
 std::array<uint64_t,4>counts;uint64_t baseBytes=16ULL*1024*1024;
 for(int i=0;i<4;i++){counts[i]=recordCount(input/("pool-"+std::to_string(i)+".bin"),i<2?88:100);baseBytes+=counts[i]*(sizeof(Item)+sizeof(uint64_t));}
 baseBytes+=counts[3]*160;require(baseBytes<MEMORY,"input pools exceed conservative memory budget");
 uint64_t total=counts[0]*counts[1];require(cursor<=total,"cursor beyond finite pair box");uint64_t initial=cursor;
 std::array<std::vector<Item>,4>p;for(int i=0;i<4;i++)p[i]=load(input/("pool-"+std::to_string(i)+".bin"),counts[i],i>=2);
 std::map<Odd,std::vector<uint32_t>>D;
 for(uint32_t d=0;d<p[3].size();d++)D[oddKey(p[3][d])].push_back(d);
 uint64_t cdScanned=0,eligible=0,nonzeroEligible=0;
 for(uint32_t c=0;c<p[2].size();c++){
  auto bucket=D.find(oddKey(p[2][c],-1));if(bucket==D.end())continue;
  for(uint32_t d:bucket->second){cdScanned++;if(pairAllowed(p[2][c],p[3][d])){eligible++;nonzeroEligible+=nonzeroOdd(p[2][c]);}}
 }
 require(eligible<uint64_t(std::numeric_limits<int32_t>::max()),"pair-chain index range exceeded");
 size_t cap=16;while(cap<2*eligible){require(cap<1ULL<<31,"hash table exceeds bounded range");cap*=2;}
 uint64_t memoryEstimate=baseBytes+cap*sizeof(int32_t)+eligible*sizeof(Entry);require(memoryEstimate<=MEMORY,"eligible pair table exceeds conservative512MiB budget");
 std::array<int32_t,20>target;std::array<uint64_t,20>weights;
 for(int k=0;k<20;k++){target[k]=(k%5==1||k%5==4)?0:46016;weights[k]=mix(2026112802876ULL+k);}
 auto hash=[&](const std::array<int32_t,20>&v){uint64_t h=0;for(int k=0;k<20;k++)h+=uint64_t(int64_t(v[k]))*weights[k];return h&hmask;};
 std::array<std::vector<uint64_t>,4>hs;for(int i=0;i<4;i++){hs[i].reserve(p[i].size());for(auto&x:p[i])hs[i].push_back(hash(x.key));}uint64_t th=hash(target);
 std::vector<int32_t>heads(cap,-1);std::vector<Entry>entries;entries.reserve(eligible);uint64_t cdBuild=0;
 for(uint32_t c=0;c<p[2].size();c++){
  auto bucket=D.find(oddKey(p[2][c],-1));if(bucket==D.end())continue;
  for(uint32_t d:bucket->second){
   cdBuild++;if(!pairAllowed(p[2][c],p[3][d]))continue;
   uint64_t h=(hs[2][c]+hs[3][d])&hmask;size_t b=mix(h)&(cap-1);entries.push_back({h,c,d,heads[b]});heads[b]=int32_t(entries.size()-1);
  }
 }
 require(cdBuild==cdScanned&&entries.size()==eligible,"two exact C-D passes disagree");
 uint64_t hits=0,matches=0,chainVisited=0;bool unfinishedChain=false;
 double prep=std::chrono::duration<double>(Clock::now()-startTime).count();auto searchStart=Clock::now();
 auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-searchStart).count();};
 auto save=[&](const char*phase){
  std::ofstream f(out/"status.json.tmp");f<<"{\"schema\":\"q6-2876-expanded-CD-exact-mitm-v1\",\"phase\":\""<<phase<<"\",\"first_cursor\":"<<initial<<",\"next_cursor\":"<<cursor<<",\"total_A_B_pairs\":"<<total<<",\"C_D_raw_pair_box\":"<<counts[2]*counts[3]<<",\"C_D_pairs_scanned\":"<<cdScanned<<",\"C_D_pairs_scanned_build\":"<<cdBuild<<",\"C_D_pairs_hashed\":"<<entries.size()<<",\"nonzero_odd_C_D_pairs_hashed\":"<<nonzeroEligible<<",\"opposite_odd_buckets_D\":"<<D.size()<<",\"hash_heads\":"<<cap<<",\"hash_coordinate_hits\":"<<hits<<",\"hash_chain_entries_visited\":"<<chainVisited<<",\"exact_20_coordinate_matches\":"<<matches<<",\"hash_bits\":"<<hb<<",\"memory_budget_bytes\":"<<MEMORY<<",\"conservative_memory_estimate_bytes\":"<<memoryEstimate<<",\"preparation_complete\":true,\"preparation_seconds\":"<<prep<<",\"search_seconds\":"<<elapsed()<<",\"unfinished_chain_at_cursor\":"<<(unfinishedChain?"true":"false")<<",\"suffix_search_complete\":"<<(cursor==total?"true":"false")<<",\"finite_pool_search_complete\":"<<((initial==0&&cursor==total)?"true":"false")<<",\"whole_chart_complete\":false,\"new_order_claimed\":false,\"odd_coordinate_convention\":\"stored NQR-minus-QR; only exact C+D cancellation is used\"}\n";f.close();require(bool(f),"status write failed");require(std::rename((out/"status.json.tmp").c_str(),(out/"status.json").c_str())==0,"atomic status failed");
 };
 std::ofstream witnesses(out/"spectral-matches.jsonl",std::ios::app);require(bool(witnesses),"cannot open match log");save("running");auto last=Clock::now();
 while(cursor<total){
  if(((cursor-initial)&65535)==0){auto now=Clock::now();if(elapsed()>=seconds)break;if(now-last>std::chrono::seconds(5)){save("running");last=now;}}
  uint32_t a=uint32_t(cursor/p[1].size()),b=uint32_t(cursor%p[1].size());uint64_t wanted=(th-hs[0][a]-hs[1][b])&hmask;
  for(int32_t j=heads[mix(wanted)&(cap-1)];j!=-1;j=entries[j].next){
   if((chainVisited++&16383)==0&&elapsed()>=seconds){unfinishedChain=true;break;}
   const auto&e=entries[j];if(e.hash!=wanted)continue;hits++;bool equal=true;
   for(int k=0;k<20;k++)if(int64_t(p[0][a].key[k])+p[1][b].key[k]+p[2][e.c].key[k]+p[3][e.d].key[k]!=target[k]){equal=false;break;}
   if(equal){
    require(oddKey(p[2][e.c],-1)==oddKey(p[3][e.d]),"matched C-D pair lost exact odd cancellation");
    matches++;witnesses<<"{\"A_B_cursor\":"<<cursor<<",\"pool_indices\":["<<a<<','<<b<<','<<e.c<<','<<e.d<<"],\"words\":["<<p[0][a].word<<','<<p[1][b].word<<','<<p[2][e.c].word<<','<<p[3][e.d].word<<"],\"all20_spectral_coordinates_match\":true,\"C_D_odd_coordinates_cancel\":true,\"literal_core_verification_pending\":true,\"new_order_claimed\":false}\n";witnesses.flush();require(bool(witnesses),"match log write failed");
   }
  }
  if(unfinishedChain)break;cursor++;
 }
 save(cursor==total?"exhausted":"bounded");std::cout<<"{\"pairs\":"<<(cursor-initial)<<",\"matches\":"<<matches<<",\"complete\":"<<((initial==0&&cursor==total)?"true":"false")<<",\"suffix_complete\":"<<(cursor==total?"true":"false")<<"}\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
