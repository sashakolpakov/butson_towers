from pathlib import Path
import hashlib,json,subprocess,shutil
root=Path('/Users/sasha/butson_towers');out=Path(__file__).resolve().parent
original=(root/'experiments/scalar_lift/hadamard_frame_search.cpp').read_text()
header=r'''// Bounded diagnostic observer; production engine remains unchanged.
#include <cstdlib>
#include <sstream>
namespace residual_diagnostic {
static uint64_t count=0;
static uint64_t limit(){const char* p=std::getenv("HADAMARD_RESIDUAL_LIMIT");return p?std::strtoull(p,nullptr,10):0;}
static bool enabled(){return limit()!=0;}
struct Finished:std::runtime_error{Finished():std::runtime_error("bounded residual diagnostic complete") {}};
static void record(int p,int m,int mu,const std::vector<int>& axes,uint64_t mask,const std::vector<int>& values){
 static std::ofstream stream(std::getenv("HADAMARD_RESIDUAL_OUTPUT"));
 if(!stream)throw std::runtime_error("cannot open residual output");
 stream<<"{\"p\":"<<p<<",\"m\":"<<m<<",\"mu\":"<<mu<<",\"states\":[";
 for(size_t i=0;i<axes.size();i++){if(i)stream<<',';stream<<2*axes[i]+int((mask>>i)&1);}
 stream<<"],\"correlations\":[";
 for(size_t i=0;i<values.size();i++){if(i)stream<<',';stream<<values[i];}
 stream<<"]}\n";
 count++;
 if(count>=limit()){stream.flush();throw Finished();}
}
}
'''
# Header follows all includes used by the diagnostic helper.
needle='namespace twisted_sign_lift {'
assert original.count(needle)==1
changed=original.replace(needle,header+'\n'+needle)
needle='                out.DCpassed++;\n                for(int l=0;l<L;l++)if(correlation(x,l))return false;'
replacement='''                out.DCpassed++;
                if(residual_diagnostic::enabled()){
                    std::vector<int> residuals(L);
                    for(int l=0;l<L;l++)residuals[l]=correlation(x,l);
                    residual_diagnostic::record(p,m,mu,axes,x,residuals);
                }
                for(int l=0;l<L;l++)if(correlation(x,l))return false;'''
assert changed.count(needle)==1
changed=changed.replace(needle,replacement)
# Diagnostic streams record actual zeros without ending collection.
needle='        if(!result.solutions.empty()){\n            witness=axes;'
assert changed.count(needle)==1
changed=changed.replace(needle,'        if(!result.solutions.empty()&&!residual_diagnostic::enabled()){\n            witness=axes;')
(out/'original.cpp').write_text(original);(out/'diagnostic.cpp').write_text(changed)
shutil.copy2(Path(__file__),out/'build-script-frozen.py')
subprocess.run(['c++','-O3','-std=c++17',str(out/'diagnostic.cpp'),'-o',str(out/'engine')],check=True)
(out/'source-manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [out/'original.cpp',out/'diagnostic.cpp',out/'build-script-frozen.py',out/'engine']},indent=2)+'\n')
print(out/'engine')
