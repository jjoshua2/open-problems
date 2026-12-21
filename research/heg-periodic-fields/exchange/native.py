from pathlib import Path
import subprocess
def make(name,s):
    cmd=f'g++ -I. -Ilattice -std=c++17 -march=native -O3 -fno-math-errno -shared -fPIC -fopenmp -x c++ - -o exchange/{name}.so'
    subprocess.run(cmd.split(),input=s,text=True,check=True)
def inject(s):
    assert '    return z;\n }\n void chain' in s
    return s.replace('    return z;\n }\n void chain','''    z+=dipole<D>(n,L,D==2,x,p+2*k+1,g,lap,true);
    return z;
 }
 void chain''').replace('#include "periodic.h"','#include "periodic.h"\n#include "exchange/dipole.h"')
make('sites',inject(Path('lattice/fermion.cpp').read_text()))
d={};exec(Path('lattice/backflow_build.py').read_text().split('subprocess.run(')[0],d)
make('twist',inject(d['src']).replace('g,lap,true);','g,lap,full);'))
d={};exec(Path('origins/cube_build.py').read_text().split('subprocess.run(')[0],d)
def square(s,n):
    s=s.replace('using namespace std;','using namespace std;\n#include "exchange/dipole.h"',1)
    s=s.replace(' Gas(int N,int U,double R,const double* params):',' const double*add;\n Gas(int N,int U,double R,const double* params):')
    s=s.replace('h(n*D),r(R){','h(n*D),r(R){add=params+'+str(n)+';')
    assert 'add=params+' in s
    assert s.count(' if(out){\n double gg=0;')==1
    return s.replace(' if(out){\n double gg=0;',' J+=dipole<D>(n,L,false,x,add,g,lap,out!=nullptr);\n if(out){\n double gg=0;')
make('cube',square(d['s'],69))
make('square',square(Path('return/native.cpp').read_text(),41))
