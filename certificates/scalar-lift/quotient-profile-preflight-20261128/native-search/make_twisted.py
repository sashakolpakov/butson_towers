from pathlib import Path
s=Path('/tmp/q6-targeted-search/search_dedup.cpp').read_text()
s=s.replace('void selftest(){',r'''
int twist_word(int word,char mode){
 int out=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++){
  int a=((mode=='P'||mode=='B')&&i)?3-i:i;
  int b=((mode=='S'||mode=='B')&&j)?3-j:j;
  out|=((word>>(3*a+b))&1)<<(3*i+j);
 }return out;
}
void selftest(){
 for(char mode:std::string("PSB")){int count=0;for(int w=0;w<512;w++){req(twist_word(twist_word(w,mode),mode)==w,"twist involution");count+=twist_word(w,mode)==w;}req(count==(mode=='B'?32:64),"fixedmask count");}
''')
s=s.replace("for(char c:modes)req(c=='R'||c=='F',\"mode must be R or F\");Model m(p,r,std::count(modes.begin(),modes.end(),'F')==1);","for(char c:modes)req(c=='R'||c=='F'||c=='P'||c=='S'||c=='B',\"unknown row mode\");Model m(p,r,std::count(modes.begin(),modes.end(),'F')==1&&std::count(modes.begin(),modes.end(),'R')==3);")
old="std::array<uint64_t,4>raw{};for(int i=0;i<4;i++){if(modes[i]=='R')req(profiles[i][4]==profiles[i][2]&&profiles[i][5]==profiles[i][1],\"R row coarse profile not inversion fixed\");raw[i]=1;for(int j=0;j<(modes[i]=='F'?6:4);j++)raw[i]*=m.choice[profiles[i][j]].size();}"
new="std::array<std::array<std::vector<int>,6>,4>choices;std::array<uint64_t,4>raw{};for(int i=0;i<4;i++){if(modes[i]!='F')req(profiles[i][4]==profiles[i][2]&&profiles[i][5]==profiles[i][1],\"coupled/reflected row coarse profile not inversion fixed\");raw[i]=1;for(int j=0;j<(modes[i]=='F'?6:4);j++){for(int word:m.choice[profiles[i][j]])if(j!=0&&j!=3||modes[i]=='R'||modes[i]=='F'||twist_word(word,modes[i])==word)choices[i][j].push_back(word);raw[i]*=choices[i][j].size();}}"
assert old in s;s=s.replace(old,new)
s=s.replace("words[q]=freewords[modes[i]=='F'?q:(q<4?q:6-q)];","words[q]=freewords[modes[i]=='F'?q:(q<4?q:6-q)];if(modes[i]!='F'&&modes[i]!='R')for(int q=4;q<6;q++)words[q]=twist_word(words[q],modes[i]);")
s=s.replace('for(int word:m.choice[profiles[i][pos]])','for(int word:choices[i][pos])')
Path('/tmp/q6-targeted-search/search_twisted.cpp').write_text(s)
