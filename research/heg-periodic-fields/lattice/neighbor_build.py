"""Build a variant allowing inter-sublattice tunneling at the orbital level."""
from pathlib import Path
import subprocess
src=Path('lattice/fermion.cpp').read_text()
src=src.replace('}else for(int j=0;j<m;j++){','''}else for(int j=0;j<2*m;j++){''')
src=src.replace('j+spin*m)*D','(j+spin*m)%n)*D')
src=src.replace('if(y>=1){A','if(y>=1){if(j>=m)continue; A')
a=src.index('          A[i][j]=f*w;')
b=src.index('       }\n    }\n    double logabs',a)
src=src[:a]+'''          auto add=[&](int idx,double weight){
             A[i][idx]+=weight*f*w;
             for(int j1=0;j1<D;j1++)d[i][idx][j1]+=weight*f*(2*b-a*w)*v[j1];
             q[i][idx]+=weight*f*((a*a*t-a*D)*w+(2*D-4*a*t)*b+4*t*c);
          };
          if(j<m){
             A[i][j]=q[i][j]=0;fill_n(d[i][j],D,0.);add(j,1.);
          }else{
             // First and second shells of orbitals of the opposite sublattice.
             auto mat=site+n*D+((j+spin*m)%n)*m;
             for(int j1=0;j1<m;j1++)if(mat[j1]!=0)add(j1,mat[j1]);
          }
''' +src[b:]
assert src.count('auto add=')==1
subprocess.run('g++ -Ilattice -std=c++17 -march=native -fno-math-errno -O3 -shared -fPIC -fopenmp -x c++ - -o lattice/neighbors.so'.split(),input=src,text=True,check=True)
