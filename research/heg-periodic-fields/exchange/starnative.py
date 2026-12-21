from pathlib import Path
import subprocess
s=Path('shells/sampler.cpp').read_text()
s=s.replace('using namespace std;','using namespace std;\n#include "exchange/dipole.h"',1)
s=s.replace('  double cost=0;','''  double dl=0;
  J+=dipole<D>(n,L,false,x,trial+185,v+1,dl,false);
  double cost=0;''')
assert s.count('trial+185')==1
subprocess.run('g++ -I. -std=c++17 -O3 -march=native -fno-math-errno -fPIC -shared -fopenmp -x c++ - -o exchange/star.so'.split(),input=s,text=True,check=True)
