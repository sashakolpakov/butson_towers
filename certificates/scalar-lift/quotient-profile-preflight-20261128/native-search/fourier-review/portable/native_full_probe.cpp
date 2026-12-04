#ifndef Q6_FULL_ENGINE
#define Q6_FULL_ENGINE "../../search_full.cpp"
#endif
#define main q6_search_program_main
#include Q6_FULL_ENGINE
#undef main
int main(){
  int p,r,words[6];
  const int phase[6][2]={{2,0},{1,1},{-1,1},{-2,0},{-1,-1},{1,-1}};
  while(std::cin>>p>>r){
    for(int&i:words)if(!(std::cin>>i))return 2;
    Model m(p,r,false);
    for(int a=0;a<6;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++){
      std::array<I,8>x{};
      for(int q=0;q<6;q++){
        auto z=m.F[words[q]][b][c];I coeff[4]={z.a,z.c,z.b,z.d};
        for(int j=0;j<4;j++){
          x[j]+=coeff[j]*phase[(a*q)%6][0];
          x[j|4]+=coeff[j]*phase[(a*q)%6][1];
        }
      }
      auto n=m.norm(x);
      std::cout<<p<<' '<<r<<' '<<a<<' '<<b<<' '<<c;
      for(auto v:x)std::cout<<' '<<v;
      for(auto v:n)std::cout<<' '<<v;
      std::cout<<'\n';
    }
  }
}
