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
using I=int64_t; using Key=std::array<int32_t,32>; using Clock=std::chrono::steady_clock;
struct Z{I a=0,b=0,c=0,d=0;};
struct Item{uint64_t word=0;Key key{};char origin='R';};
struct Part{int offset,len;std::vector<I> radicals;};
struct JoinResult{uint64_t total=0,cursor=0,cdraw=0,cdkept=0,hits=0,matches=0;bool complete=false;std::string reason;double seconds=0;};
void req(bool good,const std::string&s){if(!good)throw std::runtime_error(s);}
uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
Z add(Z x,Z y,int k){return{x.a+k*y.a,x.b+k*y.b,x.c+k*y.c,x.d+k*y.d};}
bool bound(I e,I f,I radical,I target){I gap=target-e;return gap>=0&&__int128(gap)*gap>=__int128(radical)*f*f;}

class Model{
public:
 int p,r,n,dim,ep,er;bool singlefree;I target;std::vector<Part>parts;std::vector<std::vector<int>>termlists;
 Key total{};Z F[512][2][2];std::map<int,std::vector<int>>choice;std::array<int,8>star{};std::array<I,8>rad{};
 Model(int a,int b,bool onefree=false):p(a),r(b),n(24*a*b+20),ep(a%4==1?1:-1),er(b%4==1?1:-1),singlefree(onefree),target(64LL*n){
  req(p>=3&&r>=3&&p%2&&r%2&&target<=INT32_MAX,"bad field sizes or key scale");
  for(int k=0;k<8;k++){star[k]=((k&1)?ep:1)*((k&2)?er:1)*((k&4)?-1:1);rad[k]=((k&1)?p:1LL)*((k&2)?r:1LL)*((k&4)?3:1LL);}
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
  int k=0;for(int qf=0;qf<4;qf++)for(int b=0;b<2;b++)for(int c=0;c<2;c++){
   if(!b&&!c)continue;
   int active=(b?1:0)|(c?2:0)|((qf==1||qf==2)?4:0);std::vector<int>terms;std::vector<I>rr;
   for(int mask=0;mask<8;mask++)if((mask&~active)==0&&star[mask]==1){terms.push_back(mask);rr.push_back(rad[mask]);}
   termlists.push_back(terms);parts.push_back({k,int(terms.size()),rr});total[k]=target;k+=terms.size();
  }dim=k;req(dim<=32,"key dimensions exceeded");
 }
 std::array<I,8> norm(const std::array<I,8>&x){
  std::array<I,8>ans{};
  for(int i=0;i<8;i++)ans[0]+=x[i]*x[i]*rad[i];
  for(int i=0;i<8;i++)if(x[i])for(int j=i+1;j<8;j++)if(x[j]&&star[i]==star[j]){
   int shared=i&j;I scale=((shared&1)?ep*p:1LL)*((shared&2)?er*r:1LL)*((shared&4)?-3:1LL);
   ans[i^j]+=2*star[i]*x[i]*x[j]*scale;
  }
  return ans;
 }
 bool coeffAllowed(const std::array<I,8>&v,I T){
  I gap=T-v[0];if(gap<0)return false;
  for(int k=1;k<8;k++)if(star[k]==1&&v[k]&&__int128(gap)*gap<__int128(rad[k])*v[k]*v[k])return false;
  return true;
 }
 bool spectrum(const int words[6],Key&key,bool isfree){
  const int zeta[6][2]={{2,0},{1,1},{-1,1},{-2,0},{-1,-1},{1,-1}};int k=0;
  for(int a=0;a<4;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++){
   std::array<I,8>x{};
   for(int q=0;q<6;q++){
    auto z=F[words[q]][b][c];I four[4]={z.a,z.c,z.b,z.d};auto coeff=zeta[(a*q)%6];
    for(int j=0;j<4;j++){x[j]+=four[j]*coeff[0];x[j|4]+=four[j]*coeff[1];}
   }
   auto psd=norm(x);I T=(!b&&!c&&a)?1280:target;
   if(!coeffAllowed(psd,T))return false;
   if(singlefree&&isfree)for(int j=4;j<8;j++)if(star[j]==1&&psd[j])return false;
   if(!b&&!c)continue;
   int active=(b?1:0)|(c?2:0)|((a==1||a==2)?4:0);
   for(int j=0;j<8;j++)if((j&~active)==0&&star[j]==1){req(std::abs(psd[j])<=INT32_MAX,"key overflow");key[k++]=psd[j];}
  }
  req(k==dim,"key packing mismatch");return true;
 }
 bool pairAllowed(const Item&a,const Item&b){
  for(auto z:parts){I E=I(a.key[z.offset])+b.key[z.offset],gap=target-E;if(gap<0)return false;
   for(int j=1;j<z.len;j++){I F=I(a.key[z.offset+j])+b.key[z.offset+j];if(__int128(gap)*gap<__int128(z.radicals[j])*F*F)return false;}
  }return true;
 }
};
JoinResult join(Model&m,const std::array<std::vector<Item>,4>&p,double seconds,uint64_t paircap,int hashbits,const std::filesystem::path&out){
 auto start=Clock::now();JoinResult result;result.total=uint64_t(p[0].size())*p[1].size();result.cdraw=uint64_t(p[2].size())*p[3].size();
 if(result.cdraw>paircap){result.reason="pair_generation_cap";return result;}
 std::array<uint64_t,32>w;for(int k=0;k<m.dim;k++)w[k]=mix(202611290000ULL+k);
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
   if(equal){result.matches++;witnesses<<"{\"words\":["<<p[0][a].word<<','<<p[1][b].word<<','<<p[2][c].word<<','<<p[3][d].word<<"],\"source_modes\":[\""<<p[0][a].origin<<"\",\""<<p[1][b].origin<<"\",\""<<p[2][c].origin<<"\",\""<<p[3][d].origin<<"\"],\"key_match_only\":true}\n";witnesses.flush();}
  }result.cursor++;
 }
 result.complete=true;result.reason="exhausted";result.seconds=std::chrono::duration<double>(Clock::now()-start).count();return result;
}

std::vector<std::tuple<int,uint64_t,uint64_t>> duplicate_examples;
bool retain_spectral(std::vector<Item>&pool,std::unordered_map<uint64_t,std::vector<uint32_t>>&seen,const Item&item,int dim,uint64_t mask=~0ULL,int pool_id=-1){
 uint64_t h=0;for(int j=0;j<dim;j++)h+=uint64_t(int64_t(item.key[j]))*mix(9485832ULL+j);h&=mask;
 auto&bucket=seen[h];for(auto index:bucket)if(pool[index].key==item.key){if(duplicate_examples.size()<16)duplicate_examples.push_back({pool_id,pool[index].word,item.word});return false;}
 if(pool.size()>=150000)throw std::length_error("spectral_class_memory_cap");bucket.push_back(pool.size());pool.push_back(item);return true;
}

int twist_word(int word,char mode){
 int out=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++){
  int a=((mode=='P'||mode=='B')&&i)?3-i:i;
  int b=((mode=='S'||mode=='B')&&j)?3-j:j;
  out|=((word>>(3*a+b))&1)<<(3*i+j);
 }return out;
}
void selftest(){
 for(char mode:std::string("PSB")){int count=0;for(int w=0;w<512;w++){req(twist_word(twist_word(w,mode),mode)==w,"twist involution");count+=twist_word(w,mode)==w;}req(count==(mode=='B'?32:64),"fixedmask count");}

 {std::vector<Item>p;std::unordered_map<uint64_t,std::vector<uint32_t>>seen;Item a,b,c;a.word=1;b.word=2;c.word=3;c.key[0]=2;req(retain_spectral(p,seen,a,26,1),"first spectral class");req(!retain_spectral(p,seen,b,26,1),"duplicate spectral class");req(retain_spectral(p,seen,c,26,1)&&p.size()==2,"spectral hash collision");}
 for(auto pr:{std::pair{7,17},std::pair{11,19}}){Model m(pr.first,pr.second);std::array<std::vector<Item>,4>p;
  for(int i=0;i<4;i++){Item good,bad;good.word=i+1;for(auto part:m.parts)good.key[part.offset]=m.target/4;bad=good;bad.word+=100;bad.key[0]++;p[i]={good,bad};}
  for(int hb:{1,64}){auto j=join(m,p,2,100,hb,"/tmp/q6-targeted-search/synthetic-unused.jsonl");req(j.complete&&j.matches==1,"synthetic collision test failed");}
 }
 std::cout<<"synthetic tests pass\n";
}

int main(int argc,char**argv){try{
 if(argc==2&&std::string(argv[1])=="--selftest"){selftest();return 0;}
 req(argc==8,"usage: search_full P R MODES PROFILE_TEXT OUTPUTDIR SECONDS RAWCAP");
 int p=std::stoi(argv[1]),r=std::stoi(argv[2]);std::string modes=argv[3];req(modes.size()==4,"four row modes required");
 for(char c:modes)req(c=='R'||c=='F'||c=='P'||c=='S'||c=='B'||c=='U',"unknown row mode");Model m(p,r,std::count(modes.begin(),modes.end(),'F')==1&&std::count(modes.begin(),modes.end(),'R')==3);
 std::filesystem::path out=argv[5];std::filesystem::create_directories(out);double budget=std::stod(argv[6]);uint64_t rawcap=std::stoull(argv[7]);
 int profiles[4][6];std::ifstream input(argv[4]);for(auto&row:profiles)for(int&x:row)input>>x;req(bool(input),"bad full coarse profile");
 const std::string submodes="RPSB";
 std::array<std::array<std::array<std::vector<int>,4>,4>,4>choices;
 std::array<std::array<uint64_t,4>,4>raw_modes{},accepted_modes{},unique_modes{};std::array<uint64_t,4>raw{};
 for(int i=0;i<4;i++){
  req(modes[i]=='U',"union engine requires UUUU");req(profiles[i][4]==profiles[i][2]&&profiles[i][5]==profiles[i][1],"union row coarse profile not inversion fixed");
  for(int k=0;k<4;k++){char mode=submodes[k];raw_modes[i][k]=1;
   for(int j=0;j<4;j++){for(int word:m.choice[profiles[i][j]])if(j!=0&&j!=3||mode=='R'||twist_word(word,mode)==word)choices[i][k][j].push_back(word);raw_modes[i][k]*=choices[i][k][j].size();}
   raw[i]+=raw_modes[i][k];
  }
 }
 std::array<int,4>order{0,1,2,3};std::sort(order.begin(),order.end(),[&](int i,int j){return raw[i]<raw[j];});
 std::array<std::vector<Item>,4>pools;std::array<uint64_t,4>considered{},accepted_literal{};std::array<bool,4>complete{};std::string stop="";auto start=Clock::now();
 for(int i:order){
  if(raw[i]>rawcap){stop="raw_pool_cap";break;}bool capped=false;int freewords[4]{};std::unordered_map<uint64_t,std::vector<uint32_t>>seen;
  for(int k=0;k<4&&!capped;k++){char mode=submodes[k];
   auto dfs=[&](auto&&self,int pos)->void{
    if(capped)return;
    if(pos==4){
     if((considered[i]&4095)==0&&std::chrono::duration<double>(Clock::now()-start).count()>budget){capped=true;stop="pool_generation_budget";return;}
     considered[i]++;int words[6];for(int q=0;q<6;q++)words[q]=freewords[q<4?q:6-q];if(mode!='R')for(int q=4;q<6;q++)words[q]=twist_word(words[q],mode);Item item;item.origin=mode;
     for(int q=0;q<6;q++)item.word|=uint64_t(words[q])<<(9*q);
     if(m.spectrum(words,item.key,false)){accepted_literal[i]++;accepted_modes[i][k]++;try{unique_modes[i][k]+=retain_spectral(pools[i],seen,item,m.dim,~0ULL,i);}catch(const std::length_error&e){capped=true;stop=e.what();}}return;
    }
    for(int word:choices[i][k][pos]){freewords[pos]=word;self(self,pos+1);if(capped)return;}
   };dfs(dfs,0);
  }
  complete[i]=!capped&&considered[i]==raw[i];if(!complete[i])break;if(pools[i].empty()){stop="empty_complete_pool";break;}
 }
 std::ofstream samples(out/"pool-samples.jsonl");for(int i=0;i<4;i++){std::array<int,4>count{};for(const auto&item:pools[i]){int k=submodes.find(item.origin);if(count[k]++>=3)continue;samples<<"{\"pool\":"<<i<<",\"origin\":\""<<item.origin<<"\",\"word\":"<<item.word<<",\"key\":[";for(int j=0;j<m.dim;j++){if(j)samples<<',';samples<<item.key[j];}samples<<"]}\n";}}samples.close();
 std::ofstream dup(out/"duplicate-examples.jsonl");for(auto [pool,first,second]:duplicate_examples)dup<<"{\"pool\":"<<pool<<",\"first_word\":"<<first<<",\"second_word\":"<<second<<"}\n";dup.close();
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
 f<<"{\"p\":"<<p<<",\"r\":"<<r<<",\"order\":"<<m.n<<",\"modes\":\""<<modes<<"\",\"word_encoding\":\"six9bitNwords at shifts9q, q0..5, injoinpoolpermutationorder\",\"key_dimensions\":"<<m.dim<<",\"raw_pool_words\":[";
 for(int i=0;i<4;i++){if(i)f<<',';f<<raw[i];}f<<"],\"considered\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<considered[i];}f<<"],\"accepted_literal_rows\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<accepted_literal[i];}f<<"],\"pool_sizes\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<pools[i].size();}f<<"],\"pool_complete\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<(complete[i]?"true":"false");}
 f<<"],\"join_pool_permutation\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<permutation[i];}
 f<<"],\"origin_mode_order\":\"RPSB\",\"raw_per_row_mode\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<'[';for(int k=0;k<4;k++){if(k)f<<',';f<<raw_modes[i][k];}f<<']';}
 f<<"],\"accepted_per_row_mode\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<'[';for(int k=0;k<4;k++){if(k)f<<',';f<<accepted_modes[i][k];}f<<']';}
 f<<"],\"retained_origins_per_row_mode\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<'[';for(int k=0;k<4;k++){if(k)f<<',';f<<unique_modes[i][k];}f<<']';}
 f<<"],\"AB_pairs_total\":"<<j.total<<",\"AB_pairs_checked\":"<<j.cursor<<",\"CD_pairs_raw\":"<<j.cdraw<<",\"CD_pairs_hashed\":"<<j.cdkept<<",\"coordinate_hash_hits\":"<<j.hits<<",\"exact_matches\":"<<j.matches<<",\"cell_exhausted\":"<<((empty||(all&&j.complete))?"true":"false")<<",\"stop\":\""<<stop<<"\",\"seconds\":"<<elapsed<<",\"pool_representation\":\"one actual word with originating R/P/S/B mode per exact PAF key within a fixed coarse row; existence only\",\"new_matrix_claimed\":false}\n";
 std::cout<<m.n<<" "<<modes<<" "<<stop<<" matches="<<j.matches<<" seconds="<<elapsed<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
