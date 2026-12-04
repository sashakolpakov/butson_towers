from pathlib import Path
p=Path('/tmp/q6-targeted-search');s=(p/'search_twisted.cpp').read_text()
s=s.replace('struct Item{uint64_t word=0;Key key{};};','struct Item{uint64_t word=0;Key key{};char origin=\'R\';};')
s=s.replace('"key_match_only\\\":true}\\n"','"source_modes\\\":[\\\""<<p[0][a].origin<<"\\\",\\\""<<p[1][b].origin<<"\\\",\\\""<<p[2][c].origin<<"\\\",\\\""<<p[3][d].origin<<"\\\"],\\\"key_match_only\\\":true}\\n"')
# Reject a new class at the cap only after exact key lookup has eliminated duplicates.
s=s.replace('bucket.push_back(pool.size());pool.push_back(item);return true;','if(pool.size()>=150000)throw std::length_error("spectral_class_memory_cap");bucket.push_back(pool.size());pool.push_back(item);return true;')
s=s.replace("c=='B',\"unknown row mode\"","c=='B'||c=='U',\"unknown row mode\"")
start=s.index(' std::array<std::array<std::vector<int>,6>,4>choices;')
end=s.index(' std::ofstream dup(',start)
s=s[:start]+''' const std::string submodes="RPSB";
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
''' +s[end:]
needle=' f<<"],\\\"AB_pairs_total\\\":"<<j.total'
replace=''' f<<"],\\\"origin_mode_order\\\":\\\"RPSB\\\",\\\"raw_per_row_mode\\\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<'[';for(int k=0;k<4;k++){if(k)f<<',';f<<raw_modes[i][k];}f<<']';}
 f<<"],\\\"accepted_per_row_mode\\\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<'[';for(int k=0;k<4;k++){if(k)f<<',';f<<accepted_modes[i][k];}f<<']';}
 f<<"],\\\"retained_origins_per_row_mode\\\":[";for(int i=0;i<4;i++){if(i)f<<',';f<<'[';for(int k=0;k<4;k++){if(k)f<<',';f<<unique_modes[i][k];}f<<']';}
 f<<"],\\\"AB_pairs_total\\\":"<<j.total'''
assert needle in s;s=s.replace(needle,replace)
s=s.replace('one word per full exact correlation key within each fixed coarse row; existence only, not matrix-class enumeration','one actual word with originating R/P/S/B mode per exact PAF key within a fixed coarse row; existence only')
(p/'search_union.cpp').write_text(s)
