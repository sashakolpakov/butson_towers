#ifndef Q6_TWIST_ENGINE
#define Q6_TWIST_ENGINE "../search_twisted_reviewed.cpp"
#endif
#define main q6_twisted_search_program_main
#include Q6_TWIST_ENGINE
#undef main
int main(){
  for(char mode:std::string("PSB"))for(int mask=0;mask<512;mask++)
    std::cout<<mode<<' '<<mask<<' '<<twist_word(mask,mode)<<'\n';
}
