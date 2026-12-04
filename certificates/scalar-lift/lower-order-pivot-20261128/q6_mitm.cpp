// Exact finite four-pool matching for the retained q6/2876 spectral coordinates.
// Hashes are indexes only: every colliding pair is retained and all20 integer
// coordinates are checked before emitting a candidate. No matrix claim here.
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Clock=std::chrono::steady_clock;
struct Item{uint64_t word;std::array<int32_t,20>key;};
struct Entry{uint64_t hash;uint32_t c,d;int32_t next;};
uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
void require(bool x,const char*s){if(!x)throw std::runtime_error(s);}
std::vector<Item>load(const std::filesystem::path&p){
 std::ifstream f(p,std::ios::binary|std::ios::ate);require(bool(f),"cannot read pool");auto bytes=f.tellg();require(bytes>=0&&uint64_t(bytes)%88==0,"bad pool size");
 require(uint64_t(bytes)/88<4000000,"pool exceeds bounded memory limit");std::vector<Item>out(uint64_t(bytes)/88);f.seekg(0);
 for(auto&x:out){f.read(reinterpret_cast<char*>(&x.word),8);f.read(reinterpret_cast<char*>(x.key.data()),80);}require(bool(f),"truncated pool");return out;
}
bool allowed(int64_t e,int64_t f){
 int64_t d=46016-e;if(d<0)return false;__int128 ff=f;
 return 17*ff*ff<=__int128(d)*d;
}
bool pairAllowed(const Item&a,const Item&b){
 for(int k=0;k<20;k+=5){
  if(!allowed(int64_t(a.key[k])+b.key[k],int64_t(a.key[k+1])+b.key[k+1]))return false;
  if(int64_t(a.key[k+2])+b.key[k+2]>46016)return false;
  if(!allowed(int64_t(a.key[k+3])+b.key[k+3],int64_t(a.key[k+4])+b.key[k+4]))return false;
 }return true;
}
int main(int argc,char**argv){try{
 require(argc==5||argc==6,"usage: q6_mitm POOLDIR OUTDIR SECONDS START [HASHBITS]");
 auto startTime=Clock::now();std::filesystem::path input=argv[1],out=argv[2];std::filesystem::create_directories(out);
 double seconds=std::stod(argv[3]);require(seconds>0,"positive budget required");uint64_t cursor=std::stoull(argv[4]);int hb=argc==6?std::stoi(argv[5]):64;require(hb>0&&hb<=64,"bad hash bits");uint64_t hmask=hb==64?~0ULL:((1ULL<<hb)-1);
 std::array<std::vector<Item>,4>p;
 for(int i=0;i<4;i++)p[i]=load(input/("pool-"+std::to_string(i)+".bin"));
 std::array<int32_t,20>target;std::array<uint64_t,20>weights;
 for(int k=0;k<20;k++){target[k]=(k%5==1||k%5==4)?0:46016;weights[k]=mix(2026112802876ULL+k);}
 auto hash=[&](const std::array<int32_t,20>&v){uint64_t h=0;for(int k=0;k<20;k++)h+=uint64_t(int64_t(v[k]))*weights[k];return h&hmask;};
 std::array<std::vector<uint64_t>,4>hs;for(int i=0;i<4;i++)for(auto&x:p[i])hs[i].push_back(hash(x.key));uint64_t th=hash(target);
 size_t cap=16;while(cap<2*p[2].size()*p[3].size()&&cap<(1U<<23))cap*=2;
 std::vector<int32_t>heads(cap,-1);std::vector<Entry>entries;entries.reserve(std::min<size_t>(p[2].size()*p[3].size(),2000000));uint64_t cdScanned=0;
 for(uint32_t c=0;c<p[2].size();c++)for(uint32_t d=0;d<p[3].size();d++){
  cdScanned++;if(!pairAllowed(p[2][c],p[3][d]))continue;require(entries.size()<2000000,"pair table exceeds memory cap");
  uint64_t h=(hs[2][c]+hs[3][d])&hmask;size_t b=mix(h)&(cap-1);entries.push_back({h,c,d,heads[b]});heads[b]=int32_t(entries.size()-1);
 }
 uint64_t total=uint64_t(p[0].size())*p[1].size();require(cursor<=total,"cursor beyond finite pair box");uint64_t initial=cursor,hits=0,matches=0;
 double prep=std::chrono::duration<double>(Clock::now()-startTime).count();auto searchStart=Clock::now();
 auto save=[&](const char*phase){
  std::ofstream f(out/"status.json.tmp");f<<"{\"schema\":\"q6-2876-exact-mitm-v1\",\"phase\":\""<<phase<<"\",\"first_cursor\":"<<initial<<",\"next_cursor\":"<<cursor<<",\"total_A_B_pairs\":"<<total<<",\"C_D_pairs_scanned\":"<<cdScanned<<",\"C_D_pairs_hashed\":"<<entries.size()<<",\"hash_coordinate_hits\":"<<hits<<",\"exact_20_coordinate_matches\":"<<matches<<",\"hash_bits\":"<<hb<<",\"preparation_seconds\":"<<prep<<",\"search_seconds\":"<<std::chrono::duration<double>(Clock::now()-searchStart).count()<<",\"finite_pool_search_complete\":"<<(cursor==total?"true":"false")<<",\"whole_chart_complete\":false,\"new_order_claimed\":false}\n";f.close();require(bool(f),"status write failed");require(std::rename((out/"status.json.tmp").c_str(),(out/"status.json").c_str())==0,"atomic status failed");
 };
 std::ofstream witnesses(out/"spectral-matches.jsonl",std::ios::app);require(bool(witnesses),"cannot open match log");save("running");auto last=Clock::now();
 while(cursor<total){
  if((cursor&65535)==0){auto now=Clock::now();if(std::chrono::duration<double>(now-searchStart).count()>=seconds)break;if(now-last>std::chrono::seconds(5)){save("running");last=now;}}
  uint32_t a=uint32_t(cursor/p[1].size()),b=uint32_t(cursor%p[1].size());uint64_t wanted=(th-hs[0][a]-hs[1][b])&hmask;
  for(int32_t j=heads[mix(wanted)&(cap-1)];j!=-1;j=entries[j].next){auto e=entries[j];if(e.hash!=wanted)continue;hits++;bool equal=true;
   for(int k=0;k<20;k++)if(int64_t(p[0][a].key[k])+p[1][b].key[k]+p[2][e.c].key[k]+p[3][e.d].key[k]!=target[k]){equal=false;break;}
   if(equal){matches++;witnesses<<"{\"pool_indices\":["<<a<<','<<b<<','<<e.c<<','<<e.d<<"],\"words\":["<<p[0][a].word<<','<<p[1][b].word<<','<<p[2][e.c].word<<','<<p[3][e.d].word<<"],\"all20_spectral_coordinates_match\":true,\"literal_core_verification_pending\":true,\"new_order_claimed\":false}\n";witnesses.flush();require(bool(witnesses),"match log write failed");}
  }cursor++;
 }
 save(cursor==total?"exhausted":"bounded");std::cout<<"{\"pairs\":"<<(cursor-initial)<<",\"matches\":"<<matches<<",\"complete\":"<<(cursor==total?"true":"false")<<"}\n";
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
