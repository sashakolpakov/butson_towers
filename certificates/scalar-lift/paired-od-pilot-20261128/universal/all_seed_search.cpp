#define main single_template_main
#include "search.cpp"
#undef main
int main(int argc,char**argv){try{
 require(argc==4,"usage t OUTDIR SECONDS");int t=std::stoi(argv[1]);require(t==5||t==7,"only t5/t7 bounded census");double cap=std::stod(argv[3]);require(cap>0,"positive cap");std::filesystem::path out=argv[2];std::filesystem::create_directories(out);auto overall=Clock::now();
 uint64_t rawTotal=1ULL<<(3*t),raw=0,sources=0,solved=0,hits=0,totalnodes=0;bool complete=true;
 const int inputIndex[4][4]={{0,1,2,3},{1,0,3,2},{2,3,0,1},{3,2,1,0}},inputSign[4][4]={{1,1,1,1},{1,-1,1,-1},{1,-1,-1,1},{1,1,-1,-1}};
 const int which[4][4]={{0,1,2,3},{1,0,3,2},{2,3,0,1},{3,2,1,0}};
 const int trans[4][4]={{0,0,0,0},{0,0,1,1},{0,1,0,1},{0,1,1,0}};
 const int reverse[4][4]={{0,1,1,1},{1,0,1,1},{1,1,0,1},{1,1,1,0}};
 const int slotSign[4][4]={{1,1,1,1},{-1,1,-1,1},{-1,1,1,-1},{-1,-1,1,1}};
 std::ofstream foundLog(out/"found.jsonl");
 for(uint64_t word=0;word<rawTotal;word++){
  if((word&4095)==0&&std::chrono::duration<double>(Clock::now()-overall).count()>=cap){complete=false;break;}
  raw++;int axis[7],sign[7];for(int i=0;i<t;i++){int e=(word>>(3*i))&7;axis[i]=e>>1;sign[i]=1-2*(e&1);}
  bool good=true;for(int s=1;s<=t/2&&good;s++){int sum=0;for(int i=0;i<t;i++)if(axis[i]==axis[(i+s)%t])sum+=sign[i]*sign[(i+s)%t];if(sum)good=false;}
  if(!good)continue;sources++;int T[4][7]{};for(int i=0;i<t;i++)T[axis[i]][i]=sign[i];n=4*t;L.assign(n,std::vector<int>(n));code=L;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){
   int bi=r/t,bj=c/t,i=r%t,j=c%t,k=which[bi][bj];if(reverse[bi][bj])j=t-1-j;if(trans[bi][bj])std::swap(i,j);int e=0;
   for(int v=0;v<4;v++){int a=slotSign[bi][bj]*inputSign[v][k]*T[inputIndex[v][k]][(j-i+t)%t];if(a){require(e==0,"overlap");e=a*(v+1);}}
   require(e!=0,"missing OD entry");L[r][c]=e;int v=std::abs(e)-1;code[r][c]=(v<3?(1<<(v+1)):0)|(e<0);
  }
  nodes=pruned=0;timeout=false;chosen.clear();foundRows.clear();foundCols.clear();mergeA=mergeB=-1;began=Clock::now();budget=cap-std::chrono::duration<double>(began-overall).count();if(budget<=0){complete=false;break;}
  bool found=dfs((1ULL<<n)-1,std::vector<U>(n),0);totalnodes+=nodes;if(timeout){complete=false;break;}solved++;
  if(found){
   hits++;for(auto rr:foundRows)for(auto cc:foundCols){int sg=0,vars=0;for(int r:{rr.first,rr.second})for(int c:{cc.first,cc.second}){int e=L[r][c];sg^=e<0;vars^=1<<(std::abs(e)-1);}require(sg==1&&vars==0,"symbolic witness failed");}
   foundLog<<"{\"seed_word\":"<<word<<",\"row_pairs\":[";for(size_t i=0;i<foundRows.size();i++){if(i)foundLog<<',';foundLog<<'['<<foundRows[i].first<<','<<foundRows[i].second<<']';}foundLog<<"],\"column_pairs\":[";for(size_t i=0;i<foundCols.size();i++){if(i)foundLog<<',';foundLog<<'['<<foundCols[i].first<<','<<foundCols[i].second<<']';}foundLog<<"]}\n";foundLog.flush();
   if(hits==1){std::ofstream matrix(out/"first-template.txt");matrix<<n<<'\n';for(auto row:L){for(int e:row)matrix<<e<<' ';matrix<<'\n';}std::ofstream source(out/"first-T-source.txt");source<<t<<'\n';for(int a=0;a<4;a++){for(int i=0;i<t;i++)source<<T[a][i]<<' ';source<<'\n';}}
  }
 }
 double elapsed=std::chrono::duration<double>(Clock::now()-overall).count();std::ofstream status(out/"status.json");status<<"{\"t\":"<<t<<",\"raw_words_total\":"<<rawTotal<<",\"raw_words_checked\":"<<raw<<",\"literal_periodic_T_sources\":"<<sources<<",\"templates_completely_searched\":"<<solved<<",\"universal_paired_templates_found\":"<<hits<<",\"pairing_search_nodes\":"<<totalnodes<<",\"seed_census_complete\":"<<(complete&&raw==rawTotal?"true":"false")<<",\"seconds\":"<<elapsed<<",\"scope\":\"All signed-unit periodic T seeds of this length passed through the specified Sage/CW array only; not all orthogonal designs.\",\"new_order_claimed\":false}\n";std::cout<<"{\"t\":"<<t<<",\"raw\":"<<raw<<",\"sources\":"<<sources<<",\"hits\":"<<hits<<",\"complete\":"<<(complete&&raw==rawTotal?"true":"false")<<",\"seconds\":"<<elapsed<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
