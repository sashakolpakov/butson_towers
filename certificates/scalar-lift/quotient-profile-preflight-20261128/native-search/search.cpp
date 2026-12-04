// Exact QR-orbit C6 bordered-core pilot. Integer spectral tests only.
// Symbols u^2=epsilon_p*p and v^2=epsilon_r*r retain all character labels.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using I=int64_t; using Key=std::array<int32_t,20>; using Clock=std::chrono::steady_clock;
struct Z{I a=0,b=0,c=0,d=0;};
struct Item{uint64_t word=0;Key key{};};
struct Part{int offset,len;I radical;};
struct JoinResult{uint64_t total=0,cursor=0,cdraw=0,cdkept=0,hits=0,matches=0;bool complete=false;std::string reason;double seconds=0;};
void req(bool good,const std::string&s){if(!good)throw std::runtime_error(s);}
uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
Z add(Z x,Z y,int k){return{x.a+k*y.a,x.b+k*y.b,x.c+k*y.c,x.d+k*y.d};}
bool bound(I e,I f,I radical,I target){I gap=target-e;return gap>=0&&__int128(gap)*gap>=__int128(radical)*f*f;}
class Model{
public:
 int p,r,n,dim;bool mixed;I target;std::vector<Part>parts;Key total{};Z F[512][2][2];std::map<int,std::vector<int>>choice;
 Model(int a,int b):p(a),r(b),n(24*a*b+20),mixed(a%4!=b%4),target(16LL*n){
  req(p%4==3&&(r%4==1||r%4==3),"supported fields require imaginary first factor");
  int mp=(p-1)/2,mr=(r-1)/2,w[9]={1,mr,mr,mp,mp*mr,mp*mr,mp,mp*mr,mp*mr};
  for(int mask=0;mask<512;mask++){
   int sum=0;for(int k=0;k<9;k++)sum+=(1-2*((mask>>k)&1))*w[k];choice[sum].push_back(mask);
   for(int b=0;b<2;b++)for(int c=0;c<2;c++){
    Z z;for(int i=0;i<3;i++)for(int j=0;j<3;j++){
     int sign=1-2*((mask>>(3*i+j))&1);
     I u0=i==0?2:b?-1:p-1,u1=(b&&i)?(i==1?1:-1):0;
     I v0=j==0?2:c?-1:r-1,v1=(c&&j)?(j==1?1:-1):0;
     z.a+=sign*u0*v0;z.b+=sign*u0*v1;z.c+=sign*u1*v0;z.d+=sign*u1*v1;
    }F[mask][b][c]=z;
   }
  }
  int k=0;for(int q=0;q<4;q++){
   parts.push_back({k,mixed?2:1,mixed?r:0});total[k]=target;k+=mixed?2:1;
   parts.push_back({k,1,0});total[k]=target;k++;
   parts.push_back({k,2,mixed?r:I(p)*r});total[k]=target;k+=2;
  }dim=k;req(dim<=20,"key dimension");
 }
 std::pair<I,I>norm(Z z){I E=z.a*z.a+r*z.b*z.b+p*z.c*z.c+I(p)*r*z.d*z.d;I f=mixed?2*(z.a*z.b+p*z.c*z.d):2*(z.a*z.d-z.b*z.c);return{E,f};}
 bool spectrum(const int words[4],Key&key){
  const int coef[4][4]={{1,2,2,1},{1,1,-1,-1},{1,-1,-1,1},{1,-2,2,-1}};int k=0;
  for(int a=0;a<4;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++){
   Z z;for(int q=0;q<4;q++)z=add(z,F[words[q]][b][c],coef[a][q]);auto[E,f]=norm(z);
   I T=(!b&&!c&&a)?320:target;I radical=mixed?r:I(p)*r;
   if(!bound(E,f,radical,T))return false;
   if(!b&&!c)continue;
   req(E<=INT32_MAX&&std::abs(f)<=INT32_MAX,"key overflow");key[k++]=E;
   if((mixed&&c)||(!mixed&&b&&c))key[k++]=f;
  }
  req(k==dim,"key packing mismatch");return true;
 }
 bool pairAllowed(const Item&a,const Item&b){for(auto z:parts)if(!bound(I(a.key[z.offset])+b.key[z.offset],z.len==2?I(a.key[z.offset+1])+b.key[z.offset+1]:0,z.radical,target))return false;return true;}
};
JoinResult join(Model&m,const std::array<std::vector<Item>,4>&p,double seconds,uint64_t paircap,int hashbits,const std::filesystem::path&out){
 auto start=Clock::now();JoinResult result;result.total=uint64_t(p[0].size())*p[1].size();result.cdraw=uint64_t(p[2].size())*p[3].size();
 if(result.cdraw>paircap){result.reason="pair_generation_cap";return result;}
 std::array<uint64_t,20>w;for(int k=0;k<m.dim;k++)w[k]=mix(202611290000ULL+k);
 uint64_t mask=hashbits==64?~0ULL:((1ULL<<hashbits)-1);
 auto hash=[&](const Key&key){uint64_t h=0;for(int k=0;k<m.dim;k++)h+=uint64_t(int64_t(key[k]))*w[k];return h&mask;};
 std::array<std::vector<uint64_t>,4>hs;for(int i=0;i<4;i++)for(auto&x:p[i])hs[i].push_back(hash(x.key));
 std::unordered_map<uint64_t,std::vector<std::pair<uint32_t,uint32_t>>>map;map.reserve(std::min<uint64_t>(result.cdraw,200000));
 for(uint32_t c=0;c<p[2].size();c++)for(uint32_t d=0;d<p[3].size();d++){
  if(((uint64_t(c)*p[3].size()+d)&65535)==0&&std::chrono::duration<double>(Clock::now()-start).count()>seconds){result.reason="pair_preparation_budget";return result;}
  if(!m.pairAllowed(p[2][c],p[3][d]))continue;
  if(result.cdkept>=2000000){result.reason="pair_memory_cap";return result;}
  map[(hs[2][c]+hs[3][d])&mask].push_back({c,d});result.cdkept++;
 }
 uint64_t th=hash(m.total);std::ofstream witnesses(out);
 for(uint32_t a=0;a<p[0].size();a++)for(uint32_t b=0;b<p[1].size();b++){
  if((result.cursor&65535)==0&&std::chrono::duration<double>(Clock::now()-start).count()>seconds){result.reason="matching_budget";result.seconds=std::chrono::duration<double>(Clock::now()-start).count();return result;}
  auto it=map.find((th-hs[0][a]-hs[1][b])&mask);
  if(it!=map.end())for(auto[c,d]:it->second){result.hits++;bool equal=true;
   for(int k=0;k<m.dim;k++)if(I(p[0][a].key[k])+p[1][b].key[k]+p[2][c].key[k]+p[3][d].key[k]!=m.total[k]){equal=false;break;}
   if(equal){result.matches++;witnesses<<"{\"words\":["<<p[0][a].word<<','<<p[1][b].word<<','<<p[2][c].word<<','<<p[3][d].word<<"],\"key_match_only\":true}\n";witnesses.flush();}
  }result.cursor++;
 }
 result.complete=true;result.reason="exhausted";result.seconds=std::chrono::duration<double>(Clock::now()-start).count();return result;
}
void selftest(){
 for(auto pr:{std::pair{7,17},std::pair{11,19}}){Model m(pr.first,pr.second);std::array<std::vector<Item>,4>p;
  for(int i=0;i<4;i++){Item good,bad;good.word=i+1;for(auto part:m.parts)good.key[part.offset]=m.target/4;bad=good;bad.word+=100;bad.key[0]++;p[i]={good,bad};}
  for(int hb:{1,64}){auto j=join(m,p,2,100,hb,"/tmp/q6-targeted-search/synthetic-unused.jsonl");req(j.complete&&j.matches==1,"synthetic collision test failed");}
 }
 std::cout<<"synthetic tests pass\n";
}
int main(int argc,char**argv){try{
 if(argc==2&&std::string(argv[1])=="--selftest"){selftest();return 0;}
 req(argc==7,"usage: search P R PROFILE_TEXT OUTPUTDIR SECONDS RAWCAP");int p=std::stoi(argv[1]),r=std::stoi(argv[2]);req(p>=3&&r>=3,"field orders at least3");Model m(p,r);
 std::filesystem::path out=argv[4];std::filesystem::create_directories(out);double budget=std::stod(argv[5]);uint64_t rawcap=std::stoull(argv[6]);
 int profiles[4][4];std::ifstream input(argv[3]);for(auto&row:profiles)for(int&x:row)input>>x;req(bool(input),"bad profile");
 std::array<uint64_t,4>raw{};for(int i=0;i<4;i++){raw[i]=1;for(int x:profiles[i])raw[i]*=m.choice[x].size();}
 std::array<int,4>order{0,1,2,3};std::sort(order.begin(),order.end(),[&](int i,int j){return raw[i]<raw[j];});
 std::array<std::vector<Item>,4>pools;std::array<uint64_t,4>considered{};std::array<bool,4>complete{};std::string stop="";auto start=Clock::now();
 for(int i:order){
  if(raw[i]>rawcap){stop="raw_pool_cap";break;}
  bool capped=false;for(int a:m.choice[profiles[i][0]]){if(capped)break;for(int b:m.choice[profiles[i][1]]){if(capped)break;for(int c:m.choice[profiles[i][2]]){if(capped)break;for(int d:m.choice[profiles[i][3]]){
   if((considered[i]&4095)==0&&std::chrono::duration<double>(Clock::now()-start).count()>budget){capped=true;stop="pool_generation_budget";break;}
   considered[i]++;int words[4]={a,b,c,d};Item item;item.word=uint64_t(a)|(uint64_t(b)<<9)|(uint64_t(c)<<18)|(uint64_t(d)<<27);
   if(m.spectrum(words,item.key)){if(pools[i].size()>=250000){capped=true;stop="pool_memory_cap";break;}pools[i].push_back(item);}
  }}}}
  complete[i]=!capped&&considered[i]==raw[i];
  if(!complete[i])break;
  if(pools[i].empty()){stop="empty_complete_pool";break;}
 }
 bool empty=false,all=true;for(int i=0;i<4;i++){empty|=complete[i]&&pools[i].empty();all&=complete[i];}
 JoinResult j;std::array<int,4>permutation{0,1,2,3};
 if(all&&!empty){
  uint64_t best=~0ULL;for(int c=0;c<4;c++)for(int d=c+1;d<4;d++){
   uint64_t score=uint64_t(pools[c].size())*pools[d].size();if(score>=best)continue;best=score;int k=0;for(int i=0;i<4;i++)if(i!=c&&i!=d)permutation[k++]=i;permutation[2]=c;permutation[3]=d;
  }
  std::array<std::vector<Item>,4>pp;for(int i=0;i<4;i++)pp[i]=std::move(pools[permutation[i]]);
  double remaining=budget-std::chrono::duration<double>(Clock::now()-start).count();if(remaining>0)j=join(m,pp,remaining,10000000,64,out/"matches.jsonl");else j.reason="total_budget";
  for(int i=0;i<4;i++)pools[permutation[i]]=std::move(pp[i]);stop=j.reason;
 }
 double elapsed=std::chrono::duration<double>(Clock::now()-start).count();std::ofstream f(out/"result.json");
 f<<"{\"p\":"<<p<<",\"r\":"<<r<<",\"order\":"<<m.n<<",\"key_dimensions\":"<<m.dim<<",\"raw_pool_words\":[";
 for(int i=0;i<4;i++){if(i)f<<',';f<<raw[i];}f<<"],\"considered\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<considered[i];}f<<"],\"pool_sizes\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<pools[i].size();}f<<"],\"pool_complete\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<(complete[i]?"true":"false");}
 f<<"],\"join_pool_permutation\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<permutation[i];}
 f<<"],\"AB_pairs_total\":"<<j.total<<",\"AB_pairs_checked\":"<<j.cursor<<",\"CD_pairs_raw\":"<<j.cdraw<<",\"CD_pairs_hashed\":"<<j.cdkept<<",\"coordinate_hash_hits\":"<<j.hits<<",\"exact_matches\":"<<j.matches<<",\"cell_exhausted\":"<<((empty||(all&&j.complete))?"true":"false")<<",\"stop\":\""<<stop<<"\",\"seconds\":"<<elapsed<<",\"new_matrix_claimed\":false}\n";
 std::cout<<m.n<<" "<<stop<<" matches="<<j.matches<<" seconds="<<elapsed<<std::endl;
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
