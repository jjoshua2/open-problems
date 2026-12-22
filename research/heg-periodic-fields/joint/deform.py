"""An anisotropic crystal orbital with its original compact C2 envelope and half twist."""
from pathlib import Path
import subprocess
code=Path('lattice/fermion.cpp').read_text()
code=code.replace('double f=exp(-.5*a*t);','''// x parallel to the same-spin rows is (1/2,sqrt(3)/2).
          double b0=p[1],h0=-.5*v[0]+.5*root3*v[1],h1=.5*root3*v[0]+.5*v[1];
          double av[]={a*v[0]+b0*h0,a*v[1]+b0*h1,0.};
          double z0=av[0]*v[0]+av[1]*v[1];
          double f=exp(-.5*z0);''').replace('f*(2*b-a*w)*v[j1]','f*(2*b*v[j1]-av[j1]*w)').replace('a*a*t-a*D','sq(av[0])+sq(av[1])-a*D').replace('2*D-4*a*t','2*D-4*z0')
a=code.index('    if(feat)');b=code.index('    return z;',a)
code=code[:a]+code[b:]
cmd='g++ -Ilattice -std=c++17 -O3 -march=native -ffast-math -fopenmp -shared -fPIC -x c++ - -o joint/deform.so'.replace('-ffast-math','-fno-math-errno')
subprocess.run(cmd.split(),input=code,text=True,check=True)
