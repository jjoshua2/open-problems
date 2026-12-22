"""N=120 control. Sample only signs, logs and coordinates. No Ewald or energy estimator here."""
from pathlib import Path
import subprocess
d={};exec(Path('response/build.py').read_text().split('exec(code,')[0],d)
exec(d['code'].split("make('sites'")[0],d)
exec(Path('lattice/backflow_build.py').read_text().split('subprocess.run(')[0],d)
src=d['inject'](d['src']).replace('g,lap,true);','g,lap,full);')
src=src.replace('M=32,N=64,H=192','M=60,N=120,H=240')
src=src.replace('site[32]','site[60]').replace('site+33','site+61')
src=src.replace('n==64','n==120').replace('128','240')
a=src.index('    double F[64][32]');b=src.index('    return logabs;',a)
src=src[:a]+"""
    for(int i=0;i<m;i++)for(int b=0;b<2;b++){
        double z=0.;for(int l=0;l<m;l++)z+=d[i][l][b]*I[l][i];
        gy[2*i+b+spin*120]=z;
    }
"""+src[b:]
# Cell vectors in units of the triangular primitive spacing are (10,0), (-4,6sqrt3).
head="""
inline void wrap120(double*v){
 constexpr double Lx=19.04625613727915;
 const double Ly=.6*root3*Lx;
 double b=nearbyint(v[1]/Ly);v[1]-=b*Ly;v[0]+=.4*b*Lx;
 v[0]-=Lx*nearbyint(v[0]/Lx);
}
""".replace('constexpr double Lx=19.04625613727915;','const double Lx=10*sqrt(2*pi/root3);')+d['head']
for _ in range(2):
    a=head.index('    if(tri){u[1]*=');b=head.index('    double t=0;',a)
    head=head[:a]+'    wrap120(u);\n'+head[b:]
src=src.replace('#include "exchange/dipole.h"',head)
src=src.replace('bool full=true;', '''bool full=false;
 double rel120(const double*x,const double*y,double*v)const{
    for(int a=0;a<2;a++)v[a]=x[a]-y[a];wrap120(v);return sq(v[0])+sq(v[1]);
 }''').replace('this->delta(','rel120(')
src=src.replace('full=true;l=eval(x,g,lap,sign);full=false;','')
src=src.replace('1e6*this->energy(x)/(n*r)','0.')
a=src.index('out[2]=-K');b=src.index('out[6]=',a)
src=src[:a]+'out[2]=out[3]=out[4]=out[5]=0.;'+src[b:]
assert 'gy[2*i+b+spin*120]' in src and 'this->energy' not in src
cmd='g++ -Ilattice -std=c++17 -march=native -O3 -fno-math-errno -shared -fPIC -fopenmp -x c++ - -o joint/large.so'
subprocess.run(cmd.split(),input=src,text=True,check=True)
