#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
using U=unsigned __int128;using I=int64_t;
static int pc(U x){return __builtin_popcountll(uint64_t(x))+__builtin_popcountll(uint64_t(x>>64));}
static bool allowed(I e,I f){I gap=46016-e;return gap>=0&&__int128(gap)*gap>=17*__int128(f)*f;}
int main(int argc,char**argv){
 if(argc!=5)return 2;int profile=std::stoi(argv[1]),role=std::stoi(argv[2]);double budget=std::stod(argv[4]);if(role<2||role>3||budget<=0)return 3;std::filesystem::path out(argv[3]);std::filesystem::create_directories(out);
 auto started=std::chrono::steady_clock::now();
 int w[9]={1,8,8,3,24,24,3,24,24},qcoef[4][4]={{1,2,2,1},{1,1,-1,-1},{1,-1,-1,1},{1,-2,2,-1}};
 int desiredAll[2][2][6]={{{5,5,5,5,5,5},{-9,-9,-7,-7,-7,-5}},{{5,5,5,5,5,5},{-9,-9,-5,-7,-7,-7}}};int*desired=desiredAll[profile][role-2];if(profile<0||profile>1)return 3;
 int qr7[7]={0,1,1,2,1,2,2},qr17[17];qr17[0]=0;for(int x=1;x<17;x++)qr17[x]=2;for(int x=1,i=0;i<8;i++,x=x*2%17)qr17[x]=1;
 std::vector<int>choice[239];U masks[512];U all=(U(1)<<119)-1;
 for(int p=0;p<512;p++){
  int sum=0;for(int i=0;i<9;i++)sum+=(1-2*((p>>i)&1))*w[i];choice[sum+119].push_back(p);U bits=0;
  for(int x=0;x<119;x++)if(p>>(3*qr7[x%7]+qr17[x%17])&1)bits|=U(1)<<x;masks[p]=bits;
 }
 int shifts[9];for(int i=0;i<3;i++)for(int j=0;j<3;j++){int u=i?i==1?1:3:0,v=j?j==1?1:3:0;for(int x=0;x<119;x++)if(x%7==u&&x%17==v)shifts[3*i+j]=x;}
 std::vector<int16_t>cross(512*512*9);
 for(int p=0;p<512;p++)for(int q=0;q<512;q++)for(int t=0;t<9;t++){
  int s=shifts[t];U rotated=((masks[q]<<s)&all)|(masks[q]>>(119-s));cross[(p*512+q)*9+t]=119-2*pc(masks[p]^rotated);
 }
 auto paf=[&](const int*p,int dq,int ntype){int z=0;for(int q=0;q<6;q++)z+=cross[(p[q]*512+p[(q+dq)%6])*9+ntype];return z;};
 std::ofstream bin(out/("pool-"+std::to_string(role)+".bin"),std::ios::binary);uint64_t raw=0,zeroOdd=0,passed=0;bool complete=true;
 for(int a:choice[desired[0]+119])for(int b:choice[desired[1]+119])for(int c:choice[desired[2]+119])for(int d:choice[desired[3]+119])for(int e:choice[desired[4]+119])for(int f:choice[desired[5]+119]){
  int p[6]={a,b,c,d,e,f};
  if((raw&65535)==0&&std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()>=budget){complete=false;goto finish;}
  raw++;bool good=true;std::array<int16_t,6>odd;int oi=0;
  int C[4][6];for(int q=0;q<4;q++)for(int j=0;j<3;j++){
   C[q][j]=paf(p,q,j);int R=paf(p,q,3+j),N=paf(p,q,6+j);
   if((R+N)%2)return 7;C[q][3+j]=(R+N)/2;
   if(q==1||q==2)odd[oi++]=R-N;else if(R!=N)return 8;
  }
  std::array<int32_t,20>key;int k=0;
  for(int qfreq=0;qfreq<4&&good;qfreq++)for(int seven=0;seven<2&&good;seven++){
   int g[3]={0,0,0};for(int j=0;j<3;j++)for(int q=0;q<4;q++)g[j]+=qcoef[qfreq][q]*(C[q][j]+(seven?-1:6)*C[q][3+j]);
   int E=8*(2*g[0]-g[1]-g[2]),F=8*(g[1]-g[2]);
   if(!allowed(E,F)){good=false;break;}
   if(!seven){key[k++]=E;key[k++]=F;}
   else{int e0=16*(g[0]+8*g[1]+8*g[2]);if(e0>46016){good=false;break;}key[k++]=e0;key[k++]=E;key[k++]=F;}
  }
  if(!good)continue;if(k!=20||oi!=6)return 4;passed++;bool allzero=true;for(auto z:odd)allzero&=z==0;zeroOdd+=allzero;
  uint64_t word=0;for(int q=0;q<6;q++)word|=uint64_t(p[q])<<(9*q);bin.write((char*)&word,8);bin.write((char*)key.data(),80);bin.write((char*)odd.data(),12);
 }
 finish:
 double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
 std::ofstream report(out/("expanded-pool-"+std::to_string(role)+"-preflight.json"));
 report<<"{\"schema\":\"q6-2876-nonreflective-coarse-two-free-rows-v1\",\"coarse_profile\":"<<profile<<",\"role\":"<<role<<",\"raw_words\":"<<raw<<",\"average_PSD_passed\":"<<passed<<",\"zero_odd_PAF_records\":"<<zeroOdd<<",\"complete\":"<<(complete?"true":"false")<<",\"record_bytes\":100,\"word_encoding\":\"six9bitNpatterns at shifts9*q,q0..5\",\"odd_coordinate_order\":\"Qshift1,2; eachN17class0,QR,NQR; PAF(C7QR)-PAF(C7NQR)\",\"spectrum_scope\":\"Exact average ofQ-reflected powerspectra. NecessaryloosePSDgate. OppositeoddPAFvectorsrequiredwhenpairingC,D.\",\"seconds\":"<<seconds<<"}\n";
 std::cout<<"profile "<<profile<<" role "<<role<<" raw "<<raw<<" avgPSD "<<passed<<" zeroOdd "<<zeroOdd<<" complete "<<complete<<" seconds "<<seconds<<std::endl;
}
