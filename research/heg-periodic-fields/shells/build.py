from pathlib import Path
import subprocess
def src(path):return Path(path).read_text()
path=Path('shells')
s=src('order/quad.h').replace('field<4','field<6').replace('field<2?.95:1.35','(field<2||field==4)?.95:1.35')
s=s.replace('sign=e.tag=(field%2&&','sign=((field%2||field>=4)&&').replace('?-1.:1.;','?-1.:1.;e.tag=field>=4?1.:sign;')
assert 'e.tag=field' in s
s=src('modes/dress.cpp').replace('NP=23','NP=29').replace('  c=trial;','  c=trial;\n'+s)
(path/'tensor.cpp').write_text(s)
s=src('order/flow.py').replace('range(2)','range(3)').replace('q*eta[:,:,None]','q if h==2 else q*eta[:,:,None]').replace('params[2*idx+h]','params[4+idx if h==2 else 2*idx+h]')
(path/'fields.py').write_text(s)
for name in ('tensor','moments'):
    if (path/(name+'.cpp')).exists():
        subprocess.run(['g++','-I.','-std=c++17','-march=native','-O3','-fopenmp','-fPIC','-shared','-fno-math-errno',str(path/(name+'.cpp')),'-o',str(path/(name+'.so'))],check=True)
s=src('melt/local.cpp')
m=src('shells/moments.cpp').split('using namespace std;')[1].split('extern "C"')[0].replace('#pragma omp parallel for','')
s=s.replace('using namespace std;','using namespace std;\nnamespace star {\n'+m+'\n}\n')
s=s.replace('#include "melt/local.h"','#include "melt/local.h"\n#include "shells/sample.h"')
(path/'sampler.cpp').write_text(s)
subprocess.run(['g++','-I.','-std=c++17','-march=native','-O3','-fopenmp','-fPIC','-shared','-fno-math-errno','shells/sampler.cpp','-o','shells/sampler.so'],check=True)
