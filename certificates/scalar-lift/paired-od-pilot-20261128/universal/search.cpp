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
#include <vector>
using U=unsigned __int128;using Clock=std::chrono::steady_clock;
int n,mergeA=-1,mergeB=-1;std::vector<std::vector<int>>L,code;double budget;uint64_t nodes=0,pruned=0;bool timeout=false;Clock::time_point began;
std::vector<std::pair<int,int>>chosen,foundRows,foundCols;
void require(bool v,const char*s){if(!v)throw std::runtime_error(s);}
bool balanced(const std::vector<U>&sig,U target,bool save=false){
 std::vector<U>a=sig;std::sort(a.begin(),a.end());
 for(int i=0;i<n;){int j=i+1;while(j<n&&a[j]==a[i])j++;
  U other=a[i]^target;auto lower=std::lower_bound(a.begin(),a.end(),other),upper=std::upper_bound(a.begin(),a.end(),other);
  if(upper-lower!=j-i)return false;i=j;
 }
 if(save){std::map<U,std::vector<int>>groups;for(int c=0;c<n;c++)groups[sig[c]].push_back(c);foundCols.clear();for(auto&x:groups)if(x.first<(x.first^target)){auto&other=groups[x.first^target];for(size_t j=0;j<x.second.size();j++)foundCols.push_back({x.second[j],other[j]});}}
 return true;
}
bool dfs(uint64_t free,const std::vector<U>&sig,U target){
 nodes++;if((nodes&127)==0&&std::chrono::duration<double>(Clock::now()-began).count()>=budget){timeout=true;return false;}
 if(!free){require(balanced(sig,target,true),"terminal column pairing failed");foundRows=chosen;return true;}
 int r=__builtin_ctzll(free);uint64_t rest=free^(1ULL<<r);
 for(uint64_t b=rest;b;b&=b-1){int s=__builtin_ctzll(b);std::vector<U>next(n);for(int c=0;c<n;c++)next[c]=(sig[c]<<4)|unsigned(code[r][c]^code[s][c]);U nt=(target<<4)|1;
  if(!balanced(next,nt)){pruned++;continue;}
  chosen.push_back({r,s});if(dfs(rest^(1ULL<<s),next,nt))return true;chosen.pop_back();if(timeout)return false;
 }return false;
}
int main(int argc,char**argv){try{
 require(argc==4||argc==6,"usage INPUT OUTPUT SECONDS [MERGE_A MERGE_B]");budget=std::stod(argv[3]);require(budget>0,"positive budget required");if(argc==6){mergeA=std::stoi(argv[4])-1;mergeB=std::stoi(argv[5])-1;require(0<=mergeA&&mergeA<4&&0<=mergeB&&mergeB<4&&mergeA!=mergeB,"bad merge");}
 std::ifstream in(argv[1]);in>>n;require(n>0&&n%2==0&&n<=52,"even order<=52 required");L.assign(n,std::vector<int>(n));code=L;
 for(int r=0;r<n;r++)for(int c=0;c<n;c++){int e;in>>e;require(in&&e&&std::abs(e)<=4,"bad OD entry");L[r][c]=e;int v=std::abs(e)-1;if(v==mergeB)v=mergeA;code[r][c]=(v<3?(1<<(v+1)):0)|(e<0);}
 began=Clock::now();bool found=dfs((1ULL<<n)-1,std::vector<U>(n),0);double elapsed=std::chrono::duration<double>(Clock::now()-began).count();
 if(found){require(foundRows.size()==n/2&&foundCols.size()==n/2,"incomplete pairing");for(auto rr:foundRows)for(auto cc:foundCols){int sign=0,vars=0;for(int r:{rr.first,rr.second})for(int c:{cc.first,cc.second}){int e=L[r][c],v=std::abs(e)-1;if(v==mergeB)v=mergeA;sign^=e<0;vars^=1<<v;}require(sign==1&&vars==0,"independent symbolic block check failed");}}
 std::ofstream out(argv[2]);out<<"{\"order\":"<<n<<",\"found\":"<<(found?"true":"false")<<",\"search_complete\":"<<(!timeout?"true":"false")<<",\"timed_out\":"<<(timeout?"true":"false")<<",\"nodes\":"<<nodes<<",\"rejected_row_pair_extensions\":"<<pruned<<",\"seconds\":"<<elapsed<<",\"merge\":["<<mergeA+1<<','<<mergeB+1<<"],\"row_pairs\":[";for(size_t i=0;i<foundRows.size();i++){if(i)out<<',';out<<'['<<foundRows[i].first<<','<<foundRows[i].second<<']';}out<<"],\"column_pairs\":[";for(size_t i=0;i<foundCols.size();i++){if(i)out<<',';out<<'['<<foundCols[i].first<<','<<foundCols[i].second<<']';}out<<"],\"new_order_claimed\":false}\n";std::cout<<"{\"order\":"<<n<<",\"found\":"<<(found?"true":"false")<<",\"complete\":"<<(!timeout?"true":"false")<<",\"nodes\":"<<nodes<<",\"seconds\":"<<elapsed<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
