#define main q6_twisted_search_program_main
#include "/tmp/q6-fourier-review/search_twisted_reviewed.cpp"
#undef main
int main(){
  for(char mode:std::string("PSB"))for(int mask=0;mask<512;mask++)
    std::cout<<mode<<' '<<mask<<' '<<twist_word(mask,mode)<<'\n';
}
