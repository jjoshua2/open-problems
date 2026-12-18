"""Wrap the unchanged SJB local estimator with a target-density sampler.

The reported energy is the Dirichlet-form estimator E_base + |grad U|^2/2,
while the MALA drift and acceptance use the actual trial state.
"""
from pathlib import Path
s=Path('return/large.cpp').read_text()
s=s.split('extern "C" void layer')[0]
m=Path('return/modes.cpp').read_text()
s=s.replace('#include "correction.h"',m[m.index('template<int D>'):m.index('extern "C"')])
f=Path('field.cpp').read_text()
f=f[f.index('// O(N^2) 2D comparison'):].replace('#pragma omp parallel for','')
s=s.replace('struct Wave{',f+'\nstruct Wave{')
s=s.replace('if(trial)J+=correction<D>(n,u,k,x,trial,g,lap,out!=nullptr);','')
s=s.replace(' return J;',r'''
 if(trial){
  const int order=int(trial[0]), nr=int(trial[1]), count=4*(2+3*nr);
  double w[4]={.48,.68,.95,1.35},a[32*H]={},v[H]={},old[H]={};
  modes<D>(n,u,k,x,a,order,4,w,nr);
  for(int j=0;j<count;j++)if(trial[2+j]!=0.)
   for(int b=0;b<=h;b++)v[b]+=trial[2+j]*a[j*(h+1)+b];
  if(trial[34]!=0){
   fast2(n,u,L,1,const_cast<double*>(x),old,const_cast<double*>(trial+37));
   if(trial[36])extension(n,L,1,const_cast<double*>(x),old,const_cast<double*>(trial+100));
   for(int b=0;b<=h;b++)v[b]+=trial[34]*old[b];
  }
  double arg=v[0]+trial[35],z=1+pow(arg/1.5,6),slope=pow(z,-7./6);
  J+=arg*pow(z,-1./6);
  double cost=0;
  for(int j=0;j<h;j++){double t=v[1+j]*slope;g[j]+=t;cost+=t*t;}
  if(out){out[0]=J;out[5]+=5e5*cost/n/sq(r);}
 }
 return J;''')
# Reuse the structure factors already accumulated by the base.
s=s.replace('int shell=-1,last=0;', 'int shell=-1,last=0; double extra[H]={};')
s=s.replace('double t=p[shell]', '''if(trial && trial[145]){
       double a=trial[146+shell];
       extra[0]+=a*(norm(rho)-n);
       for(int i=0;i<n;i++){
          double b=-2*a*imag(Z[i]*conj(rho));
          for(int j=0;j<D;j++)extra[1+D*i+j]+=b*v.k[j];
       }
    }
    double t=p[shell]''')
s=s.replace('double arg=v[0]', 'for(int j=0;j<=h;j++)v[j]+=extra[j]; double arg=v[0]')
Path('return/native.cpp').write_text(s)
