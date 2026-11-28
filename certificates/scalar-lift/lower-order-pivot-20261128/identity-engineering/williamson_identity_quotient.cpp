// Direct parity/S3 generation for the selected identity Williamson chart.
// The scalar source is verified by the independent literal legacy guard.
#define WILLIAMSON_AXIS_NO_MAIN
#include "williamson_axis_native.cpp"
#include <set>

static unsigned pc(uint64_t x){return __builtin_popcountll(x);}
static unsigned bit(uint64_t x){require(x!=0,"zero bit index");return __builtin_ctzll(x);}
static uint64_t maskn(int n){return n?((uint64_t(1)<<n)-1):0;}
static uint64_t total_words(int n){
 require(n>=1&&n<=31&&(n&1),"odd orbit count1..31 required");
 int L=n-1;if(!L)return 1;uint64_t q=uint64_t(1)<<(L-1);
 return q+(q-2)*(q/2-1)/6;
}

// A block varies one binary plane in reflected Gray order. Rank0 first,
// rank1 next, then the unique RREF bases of rank2 isotropic subspaces.
// The first (gauged) orbit has both plane bits zero and is not varied.
template<class Visit>static bool blocks(int n,Visit&& visit){
 int L=n-1;std::vector<uint64_t> empty;
 if(!visit(0,0,empty,false,0,1,0))return false;
 if(!L)return true;
 uint64_t q=uint64_t(1)<<(L-1),ordinal=q;
 std::vector<uint64_t> rank1;
 for(int k=0;k<L-1;k++)rank1.push_back(((uint64_t(1)<<k)|(uint64_t(1)<<(L-1)))<<1);
 if(!visit(0,0,rank1,true,1,q,0))return false;
 for(int i=0;i<L;i++)for(int j=i+1;j<L;j++){
  std::vector<int> freeX;int parity=-1;
  for(int k=i+1;k<L;k++)if(k!=j)parity=k;
  if(parity<0)continue;
  for(int k=i+1;k<L;k++)if(k!=j&&k!=parity)freeX.push_back(k);
  uint64_t x=(uint64_t(1)<<i)|(uint64_t(1)<<parity),nx=uint64_t(1)<<freeX.size();
  uint64_t tail=maskn(L)^maskn(j+1);
  for(uint64_t t=0;t<nx;t++){
   if(t)x^=(uint64_t(1)<<freeX[bit(t)])|(uint64_t(1)<<parity);
   uint64_t zeros=tail&~x,ones=tail&x;
   if(!zeros)continue; // y must be odd on x0: impossible with no such position.
   int a=bit(zeros),b=ones?int(bit(ones)):-1;
   uint64_t y=(uint64_t(1)<<j)|(uint64_t(1)<<a);
   std::vector<uint64_t> basis;
   for(int k=j+1;k<L;k++)if(k!=a&&k!=b){
    int pivot=(x>>k&1)?b:a;require(pivot>=0,"missing y parity pivot");
    basis.push_back(((uint64_t(1)<<k)|(uint64_t(1)<<pivot))<<1);
   }
   uint64_t size=uint64_t(1)<<basis.size();
   if(!visit(x<<1,y<<1,basis,false,0,size,ordinal))return false;
   ordinal+=size;
  }
 }
 require(ordinal==total_words(n),"direct generation count differs from formula");
 return true;
}

static uint64_t axis_word(uint64_t x,uint64_t y,int n){
 uint64_t word=0;for(int i=0;i<n;i++)word|=(((x>>i)&1)|(((y>>i)&1)<<1))<<(2*i);return word;
}
static uint64_t canonical_colors(uint64_t word,int n){
 int map[4]={0,-1,-1,-1},next=1;uint64_t out=0;
 for(int i=0;i<n;i++){int a=(word>>(2*i))&3;if(map[a]<0)map[a]=next++;out|=uint64_t(map[a])<<(2*i);}return out;
}
static void generator_controls(const std::filesystem::path& output){
 std::ostringstream report;report<<"{\"complete_small_generator_sets_equal\":true,\"cases\":[";bool first=true;
 for(int n:{1,3,5,7,9}){
  std::set<uint64_t> generated,expected;
  blocks(n,[&](uint64_t xb,uint64_t yb,const std::vector<uint64_t>& basis,bool vx,uint64_t lower,uint64_t upper,uint64_t base){
   for(uint64_t step=lower;step<upper;step++){
    uint64_t x=xb,y=yb,g=step^(step>>1);for(uint64_t z=g;z;z&=z-1)(vx?x:y)^=basis[bit(z)];
    uint64_t w=axis_word(x,y,n);require(canonical_colors(w,n)==w,"noncanonical generated colors");
    require(!(pc(x)&1)&&!(pc(y)&1)&&!(pc(x&y)&1),"generated class parity failed");
    require(generated.insert(w).second,"duplicate direct axis word");
   }return true;
  });
  uint64_t raw=uint64_t(1)<<(2*(n-1));
  for(uint64_t v=0;v<raw;v++){
   uint64_t word=v<<2;int count[4]={0,0,0,0};for(int i=0;i<n;i++)count[(word>>(2*i))&3]++;
   if(!(count[0]&1)||(count[1]&1)||(count[2]&1)||(count[3]&1))continue;
   expected.insert(canonical_colors(word,n));
  }
  require(generated==expected&&generated.size()==total_words(n),"direct generator differs from full raw box");
  if(!first)report<<',';first=false;report<<"{\"nonzero_orbits\":"<<n<<",\"raw_first_axis_zero_words\":"<<raw<<",\"direct_parity_S3_words\":"<<generated.size()<<"}";
 }
 report<<"]}\n";atomic_write(output,report.str());
}

// For identity action every offdiagonal coefficient is even. In F2,
// unequal(a_i,a_j)=dx+dy+dx*dy. Fixed x therefore makes signs AFFINE in y.
struct IdentitySigns{
 const Problem& q;uint64_t constant=0;std::vector<uint64_t> W,linear;
 explicit IdentitySigns(const Problem& problem):q(problem),W(q.n*q.n),linear(q.n){
  for(int ell=0;ell<q.n;ell++){
   int A=0;for(auto t:q.terms[ell]){
    require(t.delta==0,"identity coefficient has a coordinate phase");A+=t.count;
    if(t.i!=t.j&&(t.count/2)%2){W[t.i*q.n+t.j]^=uint64_t(1)<<ell;W[t.j*q.n+t.i]^=uint64_t(1)<<ell;}
   }require(A%2==1,"unsigned total parity failed");constant|=uint64_t(((A+1)/2)&1)<<ell;
  }
  for(int i=0;i<q.n;i++)for(int j=0;j<q.n;j++)linear[i]^=W[i*q.n+j];
 }
 uint64_t binary(uint64_t x)const{uint64_t out=constant;for(uint64_t z=x;z;z&=z-1)out^=linear[bit(z)];return out;}
 std::vector<uint64_t> ycoeff(uint64_t x)const{
  std::vector<uint64_t> out(q.n);for(int i=0;i<q.n;i++)for(int j=0;j<q.n;j++)if(((x>>i)^(x>>j))%2==0)out[i]^=W[i*q.n+j];return out;
 }
 uint64_t value(uint64_t x,uint64_t y)const{auto coeff=ycoeff(x);uint64_t out=binary(x);for(uint64_t z=y;z;z&=z-1)out^=coeff[bit(z)];return out;}
};

static Axis axes_of(uint64_t x,uint64_t y,int n){Axis a(n);for(int i=0;i<n;i++)a[i]=int((x>>i&1)+2*(y>>i&1));return a;}
static uint64_t negative_of(const Evaluation& e){uint64_t out=0;for(size_t i=0;i<e.signs.size();i++)if(e.signs[i]<0)out|=uint64_t(1)<<i;return out;}
static bool integer_zero(const Axis& a,uint64_t negative,const Problem& q,uint64_t& shifts){
 for(int ell=0;ell<q.n;ell++){
  int value=1-2*int(negative>>ell&1);
  for(auto t:q.terms[ell])if(a[t.i]==a[t.j])value+=t.count*(1-2*int(((negative>>t.i)^(negative>>t.j))&1));
  shifts++;require(value%4==0,"identity forced signs failed integer mod16");if(value)return false;
 }return true;
}
static std::vector<std::vector<int>> scale_operations(const Problem& q){
 std::vector<std::vector<int>> result;
 for(int u:q.representatives){std::vector<int> op;for(int r:q.representatives)op.push_back(q.index[int(int64_t(u)*r%q.p)]);result.push_back(op);}return result;
}
static bool canonical_source(const Axis& a,uint64_t negative,const std::vector<std::vector<int>>& group){
 for(const auto& op:group){
  if(a[op[0]]!=0||!(negative>>op[0]&1))continue;
  int map[4]={0,-1,-1,-1},next=1;
  for(size_t i=0;i<a.size();i++){
   int c=a[op[i]];if(map[c]<0)map[c]=next++;
   if(map[c]<a[i])return false;if(map[c]>a[i])break;
  }
 }return true;
}

struct Cursor{
 uint64_t first=0,next=0,words=0,signPass=0,rowPass=0,canonicalPass=0,shifts=0,witnesses=0,oracles=0;double elapsed=0;
};
int main(int argc,char**argv){
 try{
  if(argc==3&&std::string(argv[1])=="--self-test-generators"){generator_controls(argv[2]);return 0;}
  require(argc==7,"usage: identity INPUT OUTPUT SECONDS MAXWORDS STARTCURSOR FINGERPRINT");
  Problem q(argv[1]);require(q.action==0,"identity action required");
  require(q.p==q.m*q.m-q.m+1&&q.n==q.m-1&&(q.n&1)&&q.n<=31,"only p=m^2-m+1, odd N=m-1<=31 is supported");
  std::array<int,4> target={1+q.m,1-q.m,1-q.m,1-q.m};auto sorted=target;std::sort(sorted.begin(),sorted.end());bool has=false;
  for(auto row:q.targets){has|=row==target;std::sort(row.begin(),row.end());require(row==sorted,"row targets are outside the selected one-special-coordinate family");}
  require(has,"positive special row must be permitted at coordinate0");
  std::filesystem::path output=argv[2];std::filesystem::create_directories(output);
  int lock=::open((output/"worker.lock").c_str(),O_CREAT|O_RDWR,0600);require(lock>=0&&::flock(lock,LOCK_EX|LOCK_NB)==0,"output is already owned");
  double seconds=std::stod(argv[3]);uint64_t maxwords=std::stoull(argv[4]),start=std::stoull(argv[5]);std::string fingerprint=argv[6];
  require(std::isfinite(seconds)&&seconds>0,"finite positive seconds required");uint64_t total=total_words(q.n);require(start<=total,"cursor exceeds complete scope");
  IdentitySigns poly(q);auto group=scale_operations(q);Cursor state;state.first=state.next=start;
  {std::ifstream old(output/"checkpoint.txt");if(old){std::string magic,fp;old>>magic>>fp;require(magic=="IDENTITY_DIRECT_CURSOR_V1"&&fp==fingerprint,"checkpoint fingerprint differs");old>>state.first>>state.next>>state.words>>state.signPass>>state.rowPass>>state.canonicalPass>>state.shifts>>state.witnesses>>state.oracles>>state.elapsed;require(bool(old)&&state.next==start,"resume requires exact saved cursor");}}
  std::mt19937_64 rng(46320261128ULL);uint64_t all=maskn(q.n);
  for(int trial=0;trial<128;trial++){
   uint64_t x=rng()&all,y=rng()&all;Axis a=axes_of(x,y,q.n);auto e=evaluate(a,q,true);require(poly.value(x,y)==negative_of(e),"affine sign formula disagrees with independent integer oracle");state.oracles++;
  }
  auto began=Clock::now(),last=began;double before=state.elapsed;uint64_t session=0;bool stopped=false;
  std::signal(SIGTERM,interrupt);std::signal(SIGINT,interrupt);
  auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-began).count();};
  auto save=[&](const std::string& phase){
   state.elapsed=before+elapsed();std::ostringstream c;c<<"IDENTITY_DIRECT_CURSOR_V1\n"<<fingerprint<<'\n'<<state.first<<' '<<state.next<<' '<<state.words<<' '<<state.signPass<<' '<<state.rowPass<<' '<<state.canonicalPass<<' '<<state.shifts<<' '<<state.witnesses<<' '<<state.oracles<<' '<<std::setprecision(17)<<state.elapsed<<'\n';atomic_write(output/"checkpoint.txt",c.str());
   std::ostringstream s;s<<"{\"schema\":\"identity-Williamson-direct-parity-S3-v1\",\"p\":"<<q.p<<",\"m\":"<<q.m<<",\"mu\":"<<q.mu<<",\"action\":\"identity\",\"nonzero_orbits\":"<<q.n<<",\"pid\":"<<getpid()<<",\"updated_utc\":"<<quote(utc())<<",\"phase\":"<<quote(phase)<<",\"fingerprint\":"<<quote(fingerprint)<<",\"first_cursor\":"<<state.first<<",\"next_cursor\":"<<state.next<<",\"total_direct_words\":"<<total<<",\"words_visited\":"<<state.words<<",\"session_words\":"<<session<<",\"first_negative_passed\":"<<state.signPass<<",\"exact_row_count_passed\":"<<state.rowPass<<",\"residue_canonical_passed\":"<<state.canonicalPass<<",\"integer_shift_equations_checked\":"<<state.shifts<<",\"verified_witness_observations\":"<<state.witnesses<<",\"legacy_oracle_checks\":"<<state.oracles<<",\"elapsed_seconds\":"<<state.elapsed<<",\"session_seconds\":"<<elapsed()<<",\"chart_exhausted\":"<<((state.first==0&&state.next==total)?"true":"false")<<",\"new_order_claimed\":false,\"scope\":\"Selected identity chart, distinguished special row, negative first head, axis parity, S3 color and residue scaling gauges only. Not full Hadamard equivalence.\"}\n";atomic_write(output/"status.json",s.str());
  };
  save("running");
  unsigned wanted=(q.n+1)/2;
  bool finished=blocks(q.n,[&](uint64_t xb,uint64_t yb,const std::vector<uint64_t>& basis,bool vx,uint64_t lower,uint64_t upper,uint64_t base){
   if(base+upper<=start)return true;
   uint64_t first=std::max(lower,start>base?start-base:0);if(first>=upper)return true;
   std::vector<uint64_t> coeff=vx?poly.linear:poly.ycoeff(xb),delta;
   for(uint64_t v:basis){uint64_t d=0;for(uint64_t z=v;z;z&=z-1)d^=coeff[bit(z)];delta.push_back(d);}
   uint64_t x=xb,y=yb,g=first^(first>>1);for(uint64_t z=g;z;z&=z-1)(vx?x:y)^=basis[bit(z)];
   uint64_t negative=poly.value(x,y);
   for(uint64_t step=first;step<upper;step++){
    if(maxwords&&session>=maxwords)return false;
    if((session&65535)==0){
     if(stopping||std::filesystem::exists(output/"STOP")){stopped=true;return false;}
     if(elapsed()>=seconds)return false;
     if(Clock::now()-last>=std::chrono::seconds(5)){save("running");last=Clock::now();}
    }
    if(step>first){unsigned u=bit(step);(vx?x:y)^=basis[u];negative^=delta[u];}
    uint64_t cursor=base+step;require(cursor==state.next,"noncontiguous direct cursor");
    bool firstSign=negative&1;
    bool row=(pc(negative)==wanted&&pc(negative^x)==wanted&&pc(negative^y)==wanted&&pc(negative^x^y)==wanted);
    bool oracle=q.n<=9||((cursor&1048575)==0);Axis a;
    if(oracle){a=axes_of(x,y,q.n);auto e=evaluate(a,q,true);state.oracles++;require(negative_of(e)==negative,"streamed forced signs disagree with independent oracle");require((e.sums==target)==row,"four-popcount row gate differs from integer row sums");}
    state.words++;session++;state.next=cursor+1;
    if(q.n<=9){std::ofstream f(output/"axis-words.jsonl",std::ios::app);f<<"{\"cursor\":"<<cursor<<",\"x\":"<<x<<",\"y\":"<<y<<",\"negative\":"<<negative<<"}\n";}
    if(!firstSign)continue;state.signPass++;if(!row)continue;state.rowPass++;
    if(a.empty())a=axes_of(x,y,q.n);
    if(!canonical_source(a,negative,group))continue;state.canonicalPass++;
    if(!integer_zero(a,negative,q,state.shifts))continue;
    auto e=evaluate(a,q,true);state.oracles++;require(e.zero&&negative_of(e)==negative&&e.sums==target,"positive source failed independent compressed oracle");
    std::string witness=verify(a,e,q,fingerprint);std::ostringstream w;w<<"{\"cursor\":"<<cursor<<",\"source\":"<<witness<<"}\n";
    FILE* f=std::fopen((output/"witnesses.jsonl").c_str(),"ab");require(f!=nullptr,"cannot append source witness");std::string text=w.str();bool good=std::fwrite(text.data(),1,text.size(),f)==text.size()&&std::fflush(f)==0&&::fsync(::fileno(f))==0;int closed=std::fclose(f);require(good&&closed==0,"cannot persist source witness");
    atomic_write(output/"verified-witness.json",w.str());state.witnesses++;save("running");
   }return true;
  });
  if(finished)require(state.next==total,"complete enumeration ended at the wrong cursor");
  std::string phase=state.next==total?"exhausted":(stopped?"stopped":"bounded");save(phase);
  std::cout<<"{\"phase\":"<<quote(phase)<<",\"next_cursor\":"<<state.next<<",\"session_words\":"<<session<<",\"witness_observations\":"<<state.witnesses<<"}\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
