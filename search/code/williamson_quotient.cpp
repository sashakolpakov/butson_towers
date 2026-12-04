// Bounded C3 pilot: packed forced signs and an exact residual symmetry quotient.
// Reuse the separately audited literal input reconstruction and witness guard.
#define WILLIAMSON_AXIS_NO_MAIN
#include "williamson_axis_native.cpp"

struct PackedSigns {
 const Problem& q;
 uint64_t constant=0;
 std::vector<uint64_t> head,pair;
 explicit PackedSigns(const Problem& problem):q(problem),head(q.n),pair(q.n*q.n*16){
  require(q.action==1&&q.n<=31,"C3 quotient pilot supports at most31 nonzero orbits");
  for(int k=0;k<q.n;k++){
   int diagonal=0;std::vector<int> rotated(q.n,0);
   for(auto t:q.terms[k]){
    if(t.i==t.j){if(t.delta==0)diagonal+=t.count;else rotated[t.i]+=t.count;}
    else {
     require(t.count%2==0,"odd paired coefficient");
     if((t.count/2)%2)for(int a=0;a<4;a++)for(int b=0;b<4;b++)
      if(a==rotate(b,t.delta))pair[(t.i*q.n+t.j)*16+4*a+b]^=uint64_t(1)<<k;
    }
   }
   require(diagonal%2==1,"bad fixed-point coefficient");
   if(((diagonal+1)/2)%2)constant|=uint64_t(1)<<k;
   for(int i=0;i<q.n;i++){
    require(rotated[i]%2==0,"odd rotated diagonal");
    if((rotated[i]/2)%2)head[i]|=uint64_t(1)<<k;
   }
  }
 }
 uint64_t negatives(const Axis& axes) const {
  uint64_t value=constant;
  for(int i=0;i<q.n;i++){
   if(axes[i]==0)value^=head[i];
   for(int j=i+1;j<q.n;j++)value^=pair[(i*q.n+j)*16+4*axes[i]+axes[j]];
  }
  return value;
 }
 std::array<int,4> sums(const Axis& axes,uint64_t negative) const {
  int h=0,t=0;
  for(int i=0;i<q.n;i++)(axes[i]==0?h:t)+=1-2*int((negative>>i)&1);
  int tail=1+q.m*h+(q.m/3)*t;
  return {1-q.m*h+q.m*t,tail,tail,tail};
 }
};

struct Transformation{std::vector<int> index,phase;};
static std::vector<Transformation> transformations(const Problem& q){
 std::vector<Transformation> result;
 for(int scale:q.representatives)for(int k=0;k<3;k++){
  Transformation t;
  for(int r:q.representatives){int x=int(int64_t(scale)*r%q.p);t.index.push_back(q.index[x]);t.phase.push_back((q.phase[x]+k)%3);}
  result.push_back(t);
 }
 return result;
}
static bool canonical(const Axis& a,uint64_t negative,int first_sign,const std::vector<Transformation>& group){
 for(const auto& t:group){
  if(rotate(a[t.index[0]],t.phase[0])!=1)continue;
  if(first_sign&&1-2*int((negative>>t.index[0])&1)!=first_sign)continue;
  for(size_t i=1;i<a.size();i++){
   int b=rotate(a[t.index[i]],t.phase[i]);
   if(b<a[i])return false;
   if(b>a[i])break;
  }
 }
 return true;
}

#ifndef WILLIAMSON_QUOTIENT_NO_MAIN
int main(int argc,char** argv){
 try{
  require(argc==8,"usage: quotient input output seconds seed mode max_patterns fingerprint");
  Problem q(argv[1]);PackedSigns packed(q);auto group=transformations(q);
  std::filesystem::path output=argv[2];
  double seconds=std::stod(argv[3]);uint64_t seed=std::stoull(argv[4]),limit=std::stoull(argv[6]);
  std::string mode=argv[5],fingerprint=argv[7];
  require(std::isfinite(seconds)&&seconds>0,"finite positive budget required");
  require(mode=="random"||mode=="enumerate","invalid pilot mode");
  int first_sign=0;bool positive=true,negative=true;
  for(auto target:q.targets){
   require(target[1]==target[2]&&target[2]==target[3],"C3 target tails differ");
   int a=(target[0]-1)/q.m,b=(target[1]-1)/(q.m/3),tail=(3*a+b)/4;
   positive=positive&&tail>0;negative=negative&&tail<0;
  }
  if(positive)first_sign=1;else if(negative)first_sign=-1;
  uint64_t exhaustive=uint64_t(1)<<(2*(q.n-1));
  if(mode=="enumerate"&&(!limit||limit>exhaustive))limit=exhaustive;
  std::mt19937_64 rng(seed);
  uint64_t words=0,sign_pass=0,rows_pass=0,canonical_pass=0,zeros=0,oracle_checks=0;
  auto started=Clock::now(),last=started;
  std::signal(SIGTERM,interrupt);std::signal(SIGINT,interrupt);
  auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-started).count();};
  auto save=[&](const std::string& phase){
   std::ostringstream state;state<<"WILLIAMSON_QUOTIENT_PILOT_V1\n"<<fingerprint<<'\n'<<words<<'\n'<<rng<<'\n';
   atomic_write(output/"checkpoint.txt",state.str());
   std::ostringstream out;
   out<<"{\"schema\":\"williamson-C3-quotient-pilot-v1\",\"phase\":"<<quote(phase)
      <<",\"p\":"<<q.p<<",\"m\":"<<q.m<<",\"mu\":"<<q.mu<<",\"nonzero_orbits\":"<<q.n
      <<",\"mode\":"<<quote(mode)<<",\"seed\":"<<seed<<",\"seconds\":"<<std::setprecision(17)<<elapsed()
      <<",\"budget_seconds\":"<<seconds<<",\"first_axis\":1,\"first_sign\":"<<first_sign
      <<",\"effective_symmetry_operations\":"<<group.size()<<",\"axis_words_visited\":"<<words
      <<",\"first_sign_passed\":"<<sign_pass<<",\"row_count_passed\":"<<rows_pass
      <<",\"canonical_row_survivors\":"<<canonical_pass<<",\"verified_sources\":"<<zeros
      <<",\"legacy_oracle_comparisons\":"<<oracle_checks<<",\"gauge_box_size\":"<<exhaustive
      <<",\"chart_exhausted\":"<<((mode=="enumerate"&&words==exhaustive)?"true":"false")
      <<",\"fingerprint\":"<<quote(fingerprint)<<",\"resume_implemented\":false,\"new_order_claimed\":false}\n";
   atomic_write(output/"status.json",out.str());
  };
  save("running");std::string phase="budget_exhausted";
  while(elapsed()<seconds){
   if(stopping){phase="stopped";break;}
   if(limit&&words>=limit){phase=(mode=="enumerate"&&words==exhaustive)?"exhausted":"pattern_limit";break;}
   Axis axes(q.n);axes[0]=1;
   uint64_t cursor=words;
   for(int i=1;i<q.n;i++){axes[i]=mode=="enumerate"?int(cursor&3):int(rng()&3);cursor>>=2;}
   uint64_t signs=packed.negatives(axes);auto sums=packed.sums(axes,signs);words++;
   // The independent arithmetic path is also checked on a bounded run prefix.
   if(oracle_checks<128||(mode=="enumerate"&&q.n<=8)){
    auto oracle=evaluate(axes,q,false);require(sums==oracle.sums,"packed row sums differ");
    for(int i=0;i<q.n;i++)require(oracle.signs[i]==1-2*int((signs>>i)&1),"packed forced signs differ");
    oracle_checks++;
   }
   if(!first_sign||1-2*int(signs&1)==first_sign){
    sign_pass++;
    if(std::find(q.targets.begin(),q.targets.end(),sums)!=q.targets.end()){
     rows_pass++;
     if(canonical(axes,signs,first_sign,group)){
      canonical_pass++;auto result=evaluate(axes,q,true);
      require(result.exact_counts,"packed count gate differs");
      if(result.zero){
       std::string witness=verify(axes,result,q,fingerprint);zeros++;
       std::ofstream stream(output/"witnesses.jsonl",std::ios::app);stream<<witness<<'\n';stream.close();
       require(bool(stream),"cannot save witness");
       atomic_write(output/"verified-witness.json",witness+'\n');
       if(mode=="random"){phase="verified_source";break;}
      }
     }
    }
   }
   if(Clock::now()-last>std::chrono::seconds(5)){save("running");last=Clock::now();}
  }
  if(mode=="enumerate"&&words==exhaustive)phase="exhausted";
  save(phase);std::cout<<"{\"phase\":"<<quote(phase)<<",\"patterns\":"<<words<<",\"sources\":"<<zeros<<"}\n";
  return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif
