from pathlib import Path
s=Path('/tmp/q6-targeted-search/search_full.cpp').read_text()
needle='void selftest(){'
helper=r'''
bool retain_spectral(std::vector<Item>&pool,std::unordered_map<uint64_t,std::vector<uint32_t>>&seen,const Item&item,int dim,uint64_t mask=~0ULL){
 uint64_t h=0;for(int j=0;j<dim;j++)h+=uint64_t(int64_t(item.key[j]))*mix(9485832ULL+j);h&=mask;
 auto&bucket=seen[h];for(auto index:bucket)if(pool[index].key==item.key)return false;
 bucket.push_back(pool.size());pool.push_back(item);return true;
}
'''
s=s.replace(needle,helper+needle)
s=s.replace('void selftest(){\n','void selftest(){\n {std::vector<Item>p;std::unordered_map<uint64_t,std::vector<uint32_t>>seen;Item a,b,c;a.word=1;b.word=2;c.word=3;c.key[0]=2;req(retain_spectral(p,seen,a,26,1),"first spectral class");req(!retain_spectral(p,seen,b,26,1),"duplicate spectral class");req(retain_spectral(p,seen,c,26,1)&&p.size()==2,"spectral hash collision");}\n')
s=s.replace('std::array<uint64_t,4>considered{};','std::array<uint64_t,4>considered{},accepted_literal{};')
s=s.replace('if(raw[i]>rawcap){stop="raw_pool_cap";break;}bool capped=false;int freewords[6]{};','if(raw[i]>rawcap){stop="raw_pool_cap";break;}bool capped=false;int freewords[6]{};std::unordered_map<uint64_t,std::vector<uint32_t>>seen;')
old="if(m.spectrum(words,item.key,modes[i]=='F')){if(pools[i].size()>=150000){capped=true;stop=\"pool_memory_cap\";return;}pools[i].push_back(item);}return;"
new="if(m.spectrum(words,item.key,modes[i]=='F')){accepted_literal[i]++;if(pools[i].size()>=150000){capped=true;stop=\"spectral_class_memory_cap\";return;}retain_spectral(pools[i],seen,item,m.dim);}return;"
assert old in s;s=s.replace(old,new)
old='f<<"],\\\"pool_sizes\\\":[";'
new='f<<"],\\\"accepted_literal_rows\\\":[";for(int i=0;i<4;i++){if(i)f<<\',\';f<<accepted_literal[i];}f<<"],\\\"pool_sizes\\\":[";'
assert old in s;s=s.replace(old,new)
s=s.replace('\\\"new_matrix_claimed\\\":false}', '\\\"pool_representation\\\":\\\"one word per full exact correlation key within each fixed coarse row; existence only, not matrix-class enumeration\\\",\\\"new_matrix_claimed\\\":false}')
Path('/tmp/q6-targeted-search/search_dedup.cpp').write_text(s)
