"""Compile a three-channel factorial version from the original SJB sampler."""
from pathlib import Path
import subprocess
s=Path('return/native.cpp').read_text()
s=s.replace('double rc,p[8],f[2][2][9]', 'double rc,cut[3],p[8],f[2][3][9]')
a=s.index(' for(int s=0;s<2;s++)for(int e=0;e<2;e++){',s.index('struct Gas'))
b=s.index(' copy(params+32',a)
s=s[:a]+''' for(int e=0;e<3;e++)cut[e]=params[e*41+40]/r;
 for(int spin=0;spin<2;spin++)for(int e=0;e<3;e++){
   const auto P=params+41*e;
   auto a=f[spin][e];
   for(int j=0;j<8;j++){
     int l=j+(e!=1&&j>0);
     double v=e==1?P[16+8*spin+j]:e==0?.5*(P[j]+P[8+j]):.5*(P[j]-P[8+j])*(spin?-1:1);
     a[l]=v*pow(r,l+3);
   }
   double c=cut[e],par=1./(D+1.),anti=1./(D-1.);
   double gamma=e==0?.5*(par+anti):.5*(par-anti)*(spin?-1:1);
   if(e!=1)a[1]=(3*sq(c)*a[0]-r*gamma)/pow(c,3);
 }
'''+s[b:]
a=s.index(' if(z>=sq(rc))');b=s.index(' C T[M][D]',a)
s=s[:a]+''' double t=sqrt(z);
 for(int e=0;e<3;e++){
 if(t>=cut[e])continue;
 double b=t-cut[e];
'''+s[s.index(' auto c=f[',a):b].replace('if(!e)','if(e!=1)')+s[b:]
assert 'cut[3]' in s and s.count('if(e!=1)')==3
subprocess.run(['g++','-std=c++17','-march=native','-fPIC','-shared','-fopenmp','-O3','-fno-math-errno','-x','c++','-','-o','origins/mix.so'],input=s,text=True,check=True)
