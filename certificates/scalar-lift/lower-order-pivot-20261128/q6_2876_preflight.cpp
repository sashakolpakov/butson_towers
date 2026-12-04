#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
using I=std::int64_t;
struct Z{int a=0,b=0,c=0,d=0;};
struct S{int e=0,f=0;};
static bool allowed(I e,I f,int target=46016){I gap=I(target)-e;return gap>=0&&gap*gap>=17*f*f;}
static S norm(Z z){return{z.a*z.a+17*z.b*z.b+7*z.c*z.c+119*z.d*z.d,2*(z.a*z.b+7*z.c*z.d)};}
static Z add(Z z,Z w,int scale){z.a+=scale*w.a;z.b+=scale*w.b;z.c+=scale*w.c;z.d+=scale*w.d;return z;}
struct Candidate{std::uint64_t word;std::array<int,20> key;};
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path out(argv[1]);std::filesystem::create_directories(out);
 const int nweights[9]={1,8,8,3,24,24,3,24,24};
 int b7[2][3][2]={{{2,0},{6,0},{6,0}},{{2,0},{-1,1},{-1,-1}}};
 int b17[2][3][2]={{{2,0},{16,0},{16,0}},{{2,0},{-1,1},{-1,-1}}};
 Z F[512][2][2];std::vector<int> choices[239];
 for(int p=0;p<512;p++){
  int sum=0;for(int k=0;k<9;k++)sum+=(1-2*((p>>k)&1))*nweights[k];choices[sum+119].push_back(p);
  for(int b=0;b<2;b++)for(int c=0;c<2;c++){
   Z z;for(int i=0;i<3;i++)for(int j=0;j<3;j++){
    int sign=1-2*((p>>(3*i+j))&1),u=b7[b][i][0],v=b7[b][i][1],s=b17[c][j][0],t=b17[c][j][1];
    z.a+=sign*u*s;z.b+=sign*u*t;z.c+=sign*v*s;z.d+=sign*v*t;
   }F[p][b][c]=z;
  }
 }
 const int qcoef[4][4]={{1,2,2,1},{1,1,-1,-1},{1,-1,-1,1},{1,-2,2,-1}};
 const int profiles[4][4]={{1,-1,1,1},{1,1,1,1},{5,5,5,5},{5,7,9,7}};
 std::array<std::vector<Candidate>,4> pools;std::uint64_t considered[4]={0,0,0,0};double times[4];
 auto totalStart=std::chrono::steady_clock::now();
 for(int f=0;f<4;f++){
  auto start=std::chrono::steady_clock::now();
  for(int p0:choices[profiles[f][0]+119])for(int p1:choices[profiles[f][1]+119])for(int p2:choices[profiles[f][2]+119])for(int p3:choices[profiles[f][3]+119]){
   considered[f]++;int p[4]={p0,p1,p2,p3};Candidate item;item.word=std::uint64_t(p0)|(std::uint64_t(p1)<<9)|(std::uint64_t(p2)<<18)|(std::uint64_t(p3)<<27);int k=0;bool good=true;
   for(int a=0;a<4&&good;a++){
    for(int b=0;b<2&&good;b++)for(int c=0;c<2;c++){
     Z z;for(int q=0;q<4;q++)z=add(z,F[p[q]][b][c],qcoef[a][q]);S s=norm(z);
     int target=(!b&&!c&&a)?320:46016;
     if(!allowed(s.e,s.f,target)){good=false;break;}
     if(b==0&&c==0)continue;
     item.key[k++]=s.e;if(c)item.key[k++]=s.f;
    }
   }
   if(good){if(k!=20)return 4;pools[f].push_back(item);}
  }
  times[f]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  std::ofstream file(out/("pool-"+std::to_string(f)+".bin"),std::ios::binary);
  for(auto item:pools[f]){file.write((char*)&item.word,8);file.write((char*)item.key.data(),80);}
  std::cout<<"pool "<<f<<" considered "<<considered[f]<<" passed "<<pools[f].size()<<" seconds "<<times[f]<<std::endl;
 }
 std::uint64_t paircap=std::uint64_t(pools[2].size())*pools[3].size(),pairscanned=0,pairpassed=0;bool paircomplete=paircap<=20000000;
 std::uint64_t limit=paircomplete?paircap:1000000;
 for(auto c:pools[2]){for(auto d:pools[3]){
  if(pairscanned>=limit)break;pairscanned++;bool good=true;
  for(int a=0;a<4&&good;a++){
   int k=a*5;
   if(!allowed(I(c.key[k])+d.key[k],I(c.key[k+1])+d.key[k+1])){good=false;break;}
   if(I(c.key[k+2])+d.key[k+2]>46016){good=false;break;}
   if(!allowed(I(c.key[k+3])+d.key[k+3],I(c.key[k+4])+d.key[k+4])){good=false;break;}
  }
  pairpassed+=good;
 }if(pairscanned>=limit)break;}
 double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-totalStart).count();
 std::ofstream report(out/"preflight.json");report<<"{\"schema\":\"q6-2876-exact-spectrum-preflight-v1\",\"N_orbit_weights\":[1,8,8,3,24,24,3,24,24],\"Q_orbit_order\":[0,1,2,3],\"word_encoding\":\"four 9-bit fibre words at shifts0,9,18,27; Nindex=3*C7class+C17class; each class0,QR,NQR\",\"record_bytes\":88,\"coordinate_count\":20,\"profiles\":[";
 for(int f=0;f<4;f++){if(f)report<<',';report<<"{\"Q_coset_orbit_sums\":[";for(int j=0;j<4;j++){if(j)report<<',';report<<profiles[f][j];}report<<"],\"considered\":"<<considered[f]<<",\"single_block_PSD_passed\":"<<pools[f].size()<<",\"seconds\":"<<times[f]<<"}";}
 report<<"],\"C_D_raw_pair_cap\":"<<paircap<<",\"C_D_pairs_scanned\":"<<pairscanned<<",\"C_D_pairs_PSD_passed\":"<<pairpassed<<",\"C_D_pair_scan_complete\":"<<(paircomplete?"true":"false")<<",\"seconds\":"<<elapsed<<",\"scope\":\"Exact integer spectral necessary filters only; no four-block match or lifted core claimed. Pair prefixes are lexicographic, not probability samples.\"}\n";
 std::cout<<"C_D pairs cap "<<paircap<<" scanned "<<pairscanned<<" passed "<<pairpassed<<" complete "<<paircomplete<<" seconds "<<elapsed<<std::endl;
}
