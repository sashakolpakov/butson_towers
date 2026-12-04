// Synthetic matcher diagnostic using actual accepted sign rows. No Hadamard claim.
#define main native_search_main
#include "search_union.cpp"
#undef main
int main(int argc,char**argv){try{
 req(argc==2,"usage: actual_join_probe OUTPUTDIR");std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 Model m(11,9);std::pair<uint64_t,char>fixtures[4][3]={{{8143441395043902ULL,'R'},{8151120825929278ULL,'R'},{8151138005798462ULL,'R'}},
{{8209747755782777ULL,'R'},{8209748024218233ULL,'R'},{8209755271975545ULL,'R'}},
{{6028325007742585ULL,'R'},{6028462447220345ULL,'R'},{6032173313119865ULL,'R'}},
{{6028316686243387ULL,'R'},{6028316954678843ULL,'R'},{6028324202436155ULL,'R'}}};
 std::array<std::vector<Item>,4>original;Key expected{};
 for(int i=0;i<4;i++)for(int j=0;j<3;j++){
  Item item;item.word=fixtures[i][j].first;item.origin=fixtures[i][j].second;int words[6];for(int q=0;q<6;q++)words[q]=(item.word>>(9*q))&511;
  req(m.spectrum(words,item.key,false),"actual fixture failed original native PSD gate");original[i].push_back(item);
  if(j==0)for(int k=0;k<m.dim;k++)expected[k]+=item.key[k];
 }
 // The diagnostic target is the known four-row sum, which is generally not a source target.
 // Relax the scalar necessary PSD bound to make it vacuous for these tiny finite pools.
 m.total=expected;m.target=1LL<<40;std::array<int,4>perm{2,0,3,1};std::array<std::vector<Item>,4>pools;
 for(int i=0;i<4;i++)pools[i]=original[perm[i]];
 std::ofstream report(out/"probe-results.json");report<<"{\"diagnostic_only\":true,\"no_Hadamard_claim\":true,\"p\":11,\"r\":9,\"join_pool_permutation\":[2,0,3,1],\"cases\":[";bool first=true;
 for(int hb:{1,64})for(bool negative:{false,true}){
  m.total=expected;if(negative)m.total[0]=-2;
  auto file=out/(std::string(negative?"negative-":"positive-")+std::to_string(hb)+".jsonl");auto j=join(m,pools,10,1000,hb,file);
  req(j.complete,"actual-row join incomplete");req(negative?j.matches==0:j.matches>=1,"actual-row join wrong match count");
  if(hb==1)req(j.hits>j.matches,"one-bit collision branch was not exercised");
  if(!first)report<<',';first=false;report<<"{\"hash_bits\":"<<hb<<",\"negative_target\":"<<(negative?"true":"false")<<",\"complete\":true,\"hash_hits\":"<<j.hits<<",\"exact_matches\":"<<j.matches<<'}';
 }
 report<<"]}\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
