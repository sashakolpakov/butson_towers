// Complete Gray-order enumeration with exact quadratic forced-sign updates.
#define WILLIAMSON_QUOTIENT_NO_MAIN
#include "williamson_quotient.cpp"

struct SignPolynomial {
 const Problem& q;
 int bits,bytes;
 uint64_t constant;
 std::vector<uint64_t> linear,quadratic,derivative;
 explicit SignPolynomial(const Problem& problem,const PackedSigns& packed):q(problem),bits(2*(q.n-1)),bytes((bits+7)/8),linear(bits),quadratic(bits*bits),derivative(bits*bytes*256){
  Axis axes(q.n,0);axes[0]=1;constant=packed.negatives(axes);
  for(int j=0;j<bits;j++){
   axes[1+j/2]^=1<<(j%2);linear[j]=packed.negatives(axes)^constant;axes[1+j/2]^=1<<(j%2);
  }
  for(int j=0;j<bits;j++)for(int k=0;k<j;k++){
   axes[1+j/2]^=1<<(j%2);axes[1+k/2]^=1<<(k%2);
   uint64_t value=packed.negatives(axes)^constant^linear[j]^linear[k];
   quadratic[j*bits+k]=quadratic[k*bits+j]=value;
   axes[1+j/2]^=1<<(j%2);axes[1+k/2]^=1<<(k%2);
  }
  for(int j=0;j<bits;j++)for(int block=0;block<bytes;block++)for(unsigned v=1;v<256;v++){
   int low=__builtin_ctz(v),k=8*block+low;
   derivative[(j*bytes+block)*256+v]=derivative[(j*bytes+block)*256+(v&(v-1))]^(k<bits?quadratic[j*bits+k]:0);
  }
 }
 uint64_t delta(int j,uint64_t old_word)const{
  uint64_t value=linear[j];
  for(int block=0;block<bytes;block++)value^=derivative[(j*bytes+block)*256+((old_word>>(8*block))&255)];
  return value;
 }
 uint64_t evaluate(uint64_t word)const{
  uint64_t value=constant;
  for(int j=0;j<bits;j++)if((word>>j)&1){
   value^=linear[j];for(int k=0;k<j;k++)if((word>>k)&1)value^=quadratic[j*bits+k];
  }
  return value;
 }
};

static bool full_correlations_zero(const Axis& axes,uint64_t negative,const Problem& q,uint64_t& shifts){
 for(int k=0;k<q.n;k++){
  int value=1-2*int((negative>>k)&1);
  for(auto term:q.terms[k])if(axes[term.i]==rotate(axes[term.j],term.delta))
   value+=term.count*(1-2*int(((negative>>term.i)^(negative>>term.j))&1));
  shifts++;
  require(value%4==0,"incremental signs failed mod16");
  if(value!=0)return false;
 }
 return true;
}

int main(int argc,char** argv){
 try{
  require(argc==8,"usage: gray input output seconds seed mode max_patterns fingerprint");
  Problem q(argv[1]);PackedSigns packed(q);SignPolynomial poly(q,packed);auto group=transformations(q);
  std::filesystem::path output=argv[2];
  double seconds=std::stod(argv[3]);uint64_t seed=std::stoull(argv[4]),limit=std::stoull(argv[6]);
  std::string mode=argv[5],fingerprint=argv[7];
  {
   std::ostringstream proof;
   proof<<"{\"p\":"<<q.p<<",\"m\":"<<q.m<<",\"mu\":"<<q.mu
        <<",\"constant\":"<<poly.constant<<",\"linear\":"<<array(poly.linear)
        <<",\"quadratic_row_major\":"<<array(poly.quadratic)<<",\"first_axis\":1}\n";
   atomic_write(output/"sign-polynomial.json",proof.str());
  }
  require(std::isfinite(seconds)&&seconds>0,"finite positive budget required");
  require(mode=="enumerate","Gray engine requires enumeration");
  int first_sign=0;bool positive=true,negative=true;
  std::vector<std::pair<int,int>> nets;
  std::vector<int> negative_counts;
  for(auto target:q.targets){
   require(target[1]==target[2]&&target[2]==target[3],"C3 target tails differ");
   int a=(target[0]-1)/q.m,b=(target[1]-1)/(q.m/3),h=(b-a)/4,t=(3*a+b)/4;
   require((b-a)%4==0&&(3*a+b)%4==0,"nonintegral signed axis counts");
   nets.push_back({h,t});negative_counts.push_back((q.n-h-t)/2);
   positive=positive&&t>0;negative=negative&&t<0;
  }
  if(positive)first_sign=1;else if(negative)first_sign=-1;
  uint64_t exhaustive=uint64_t(1)<<poly.bits;
  if(!limit||limit>exhaustive)limit=exhaustive;
  // Validate reconstruction and every derivative at high-bit assignments.
  std::mt19937_64 rng(seed);Axis axes(q.n,0);axes[0]=1;
  for(int trial=0;trial<256;trial++){
   uint64_t word=rng()&(exhaustive-1);
   for(int i=1;i<q.n;i++)axes[i]=int((word>>(2*(i-1)))&3);
   uint64_t expected=packed.negatives(axes);
   require(poly.evaluate(word)==expected,"quadratic sign reconstruction failed");
   for(int j=0;j<poly.bits;j++){
    axes[1+j/2]^=1<<(j%2);
    require((expected^packed.negatives(axes))==poly.delta(j,word),"quadratic derivative failed");
    axes[1+j/2]^=1<<(j%2);
   }
  }
  axes.assign(q.n,0);axes[0]=1;
  uint64_t gray=0,signs=poly.constant,head=((uint64_t(1)<<q.n)-1)^1;
  uint64_t words=0,sign_pass=0,rows_pass=0,canonical_pass=0,zeros=0,oracle_checks=0,shifts=0;
  auto started=Clock::now(),last=started;
  std::signal(SIGTERM,interrupt);std::signal(SIGINT,interrupt);
  auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-started).count();};
  auto save=[&](const std::string& phase){
   std::ostringstream state;state<<"WILLIAMSON_GRAY_ENUMERATION_V1\n"<<fingerprint<<'\n'<<words<<' '<<gray<<' '<<signs<<' '<<head<<'\n';
   atomic_write(output/"checkpoint.txt",state.str());
   std::ostringstream out;
   out<<"{\"schema\":\"williamson-C3-gray-search-v1\",\"phase\":"<<quote(phase)
      <<",\"p\":"<<q.p<<",\"m\":"<<q.m<<",\"mu\":"<<q.mu<<",\"nonzero_orbits\":"<<q.n
      <<",\"mode\":\"enumerate\",\"word_order\":\"binary-reflected-Gray\",\"pid\":"<<getpid()<<",\"seed\":"<<seed
      <<",\"seconds\":"<<std::setprecision(17)<<elapsed()<<",\"budget_seconds\":"<<seconds
      <<",\"first_axis\":1,\"first_sign\":"<<first_sign<<",\"effective_symmetry_operations\":"<<group.size()
      <<",\"axis_words_visited\":"<<words<<",\"first_sign_passed\":"<<sign_pass<<",\"row_count_passed\":"<<rows_pass
      <<",\"canonical_row_survivors\":"<<canonical_pass<<",\"verified_sources\":"<<zeros
      <<",\"legacy_oracle_comparisons\":"<<oracle_checks<<",\"exact_shift_evaluations\":"<<shifts
      <<",\"gauge_box_size\":"<<exhaustive<<",\"quadratic_random_controls\":256,\"derivative_table_bytes\":"<<poly.derivative.size()*sizeof(uint64_t)
      <<",\"chart_exhausted\":"<<(words==exhaustive?"true":"false")
      <<",\"fingerprint\":"<<quote(fingerprint)<<",\"resume_implemented\":false,\"new_order_claimed\":false}\n";
   atomic_write(output/"status.json",out.str());
  };
  save("running");std::string phase="budget_exhausted";
  while(words<limit){
   if((words&65535)==0){
    if(stopping){phase="stopped";break;}
    if(elapsed()>=seconds)break;
    if(Clock::now()-last>std::chrono::seconds(5)){save("running");last=Clock::now();}
   }
   if(oracle_checks<128||q.n<=8||(words&((uint64_t(1)<<24)-1))==0){
    auto oracle=::evaluate(axes,q,false);require(signs==packed.negatives(axes),"Gray update differs from pair reconstruction");
    for(int i=0;i<q.n;i++)require(oracle.signs[i]==1-2*int((signs>>i)&1),"Gray update differs from legacy signs");
    oracle_checks++;
   }
   if(!first_sign||1-2*int(signs&1)==first_sign){
    sign_pass++;
    int negatives=__builtin_popcountll(signs);
    if(std::find(negative_counts.begin(),negative_counts.end(),negatives)!=negative_counts.end()){
     int h=__builtin_popcountll(head)-2*__builtin_popcountll(head&signs);
     int t=q.n-2*negatives-h;
     if(std::find(nets.begin(),nets.end(),std::make_pair(h,t))!=nets.end()){
      rows_pass++;
      if(canonical(axes,signs,first_sign,group)){
       canonical_pass++;
       if(full_correlations_zero(axes,signs,q,shifts)){
        auto result=::evaluate(axes,q,true);require(result.zero,"independent full evaluator disagrees");
        std::string witness=verify(axes,result,q,fingerprint);zeros++;
        std::ofstream stream(output/"witnesses.jsonl",std::ios::app);stream<<witness<<'\n';stream.close();require(bool(stream),"cannot save witness");
        atomic_write(output/"verified-witness.json",witness+'\n');save("running");
       }
      }
     }
    }
   }
   words++;
   if(words<exhaustive){
    int changed=__builtin_ctzll(words),position=1+changed/2;
    signs^=poly.delta(changed,gray);gray^=uint64_t(1)<<changed;
    axes[position]=int((gray>>(2*(position-1)))&3);
    if(axes[position]==0)head|=uint64_t(1)<<position;else head&=~(uint64_t(1)<<position);
   }
  }
  if(words==exhaustive)phase="exhausted";else if(words==limit)phase="pattern_limit";
  save(phase);std::cout<<"{\"phase\":"<<quote(phase)<<",\"patterns\":"<<words<<",\"sources\":"<<zeros<<"}\n";
  return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
