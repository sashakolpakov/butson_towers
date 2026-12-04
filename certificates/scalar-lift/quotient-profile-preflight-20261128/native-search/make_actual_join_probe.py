from pathlib import Path
import json
p=Path(__file__).resolve().parent
samples=[json.loads(s)for s in(p/'union-H2396-c2'/'pool-samples.jsonl').read_text().splitlines()]
selected=[]
for i in range(4):
 rows=[s for s in samples if s['pool']==i][:3];assert len(rows)==3
 selected.append(rows)
fixtures=',\n'.join('{'+','.join('{'+str(s['word'])+'ULL,\''+s['origin']+'\'}'for s in row)+'}'for row in selected)
source='''// Synthetic matcher diagnostic using actual accepted sign rows. No Hadamard claim.
#define main native_search_main
#include "search_union.cpp"
#undef main
int main(int argc,char**argv){try{
 req(argc==2,"usage: actual_join_probe OUTPUTDIR");std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 Model m(11,9);std::pair<uint64_t,char>fixtures[4][3]={FIXTURES};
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
 std::ofstream report(out/"probe-results.json");report<<"{\\\"diagnostic_only\\\":true,\\\"no_Hadamard_claim\\\":true,\\\"p\\\":11,\\\"r\\\":9,\\\"join_pool_permutation\\\":[2,0,3,1],\\\"cases\\\":[";bool first=true;
 for(int hb:{1,64})for(bool negative:{false,true}){
  m.total=expected;if(negative)m.total[0]=-2;
  auto file=out/(std::string(negative?"negative-":"positive-")+std::to_string(hb)+".jsonl");auto j=join(m,pools,10,1000,hb,file);
  req(j.complete,"actual-row join incomplete");req(negative?j.matches==0:j.matches>=1,"actual-row join wrong match count");
  if(hb==1)req(j.hits>j.matches,"one-bit collision branch was not exercised");
  if(!first)report<<',';first=false;report<<"{\\\"hash_bits\\\":"<<hb<<",\\\"negative_target\\\":"<<(negative?"true":"false")<<",\\\"complete\\\":true,\\\"hash_hits\\\":"<<j.hits<<",\\\"exact_matches\\\":"<<j.matches<<'}';
 }
 report<<"]}\\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\\n';return 1;}}
'''.replace('FIXTURES',fixtures)
(p/'actual_join_probe.cpp').write_text(source)
(p/'actual_join_fixtures.json').write_text(json.dumps(dict(scope='Synthetic matching target made from actual accepted independent sign rows. No Hadamard source or matrix claim.',p=11,r=9,selected=selected),indent=2)+'\n')
