// Diagnostic target is a known sum of actual rows, not a Hadamard source.
#define CONTINUOUS_NO_MAIN
#include "continuous.cpp"
int main(int argc,char**argv){try{req(argc==2,"usage: diagnostic OUTDIR");std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 Model model(11,9,false);uint64_t fixture[4][3]={{8143441395043902ULL,8151120825929278ULL,8151138005798462ULL},
{8209747755782777ULL,8209748024218233ULL,8209755271975545ULL},
{6028325007742585ULL,6028462447220345ULL,6032173313119865ULL},
{6028316686243387ULL,6028316954678843ULL,6028324202436155ULL}};std::array<RowState,4>rows;Key target{};
 for(int i=0;i<4;i++)for(int j=0;j<3;j++){Item item;item.word=fixture[i][j];int words[6];for(int q=0;q<6;q++)words[q]=(item.word>>(9*q))&511;req(model.spectrum(words,item.key,true),"actual fixture rejected");rows[i].items.push_back(item);if(j==0)for(int k=0;k<model.dim;k++)target[k]+=item.key[k];}
 model.target=1LL<<40;std::array<int,4>perm{2,0,3,1};std::array<std::vector<Item>,4>pools;for(int i=0;i<4;i++)pools[i]=rows[perm[i]].items;
 std::ofstream receipt(out/"control.json");receipt<<"{\"diagnostic_only\":true,\"cases\":[";bool first=true;
 for(int bits:{1,64})for(bool negative:{false,true}){model.total=target;if(negative)model.total[0]=-2;SampleJoin result;Monitor monitor;monitor.rows=&rows;monitor.join=&result;monitor.seed=991;monitor.p=11;monitor.r=9;monitor.permutation=perm;
  std::string label=std::string(negative?"negative-":"positive-")+std::to_string(bits);auto path=out/(label+".jsonl");auto result2=sampled_join(model,pools,perm,"FFFF",991,1000,bits,30,monitor,path);
  req(result2.cd_complete&&result2.ab_complete,"diagnostic incomplete");req(negative?result2.matches==0:result2.matches==1,"diagnostic match count");if(bits==1)req(result2.hits==81,"one-bit collisions not exercised");
  if(!first)receipt<<',';first=false;receipt<<"{\"label\":\""<<label<<"\",\"hash_hits\":"<<result2.hits<<",\"matches\":"<<result2.matches<<'}';}
 receipt<<"]}\n";return 0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
