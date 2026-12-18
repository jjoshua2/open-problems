"""Reuse wave's tested amplitude and symmetric walk, excluding its determinant."""
from pathlib import Path
s=Path('wave/fast.cpp').read_text()
j=s[:s.index('template<int D> void batch')]
j=j[:j.index('  for(int off:{0,u})')]+j[j.index('  if(order==8)J+=res'):]
w=s[s.index(' constexpr int h=42;'):s.index('// Fixed symmetric')]
w=w.replace('constexpr int h=42;', 'int h=n*D;').replace('.3*cbrt(4*pi/3)', '.3*(D==3?cbrt(4*pi/3):sqrt(pi))').replace('array<double,h>', 'array<double,Ld>').replace('for(auto &a:x[i])a=', 'for(int j=0;j<h;j++)x[i][j]=').replace('double y[h]', 'double y[Ld]').replace('g.val(x[i].data(),o,c,s)','value(x[i].data())').replace('g.val(y,o,c,s)','value(y)').replace('copy(x[i].begin(),x[i].end(),','copy(x[i].begin(),x[i].begin()+h,')
source=Path('nodes/node.cpp').read_text().replace('#include "../wave/fast.cpp"',j)
source+="""
template<int D> void generate(int n,double r,double*p,double*c,double*s,double*v,int seed,int chains,int burn,int thin,int count,double*out,double*stats){
 Node<D> g(n,n/2,r,p);
 auto value=[&](const double*x){return g.val(x,D==3?8:6,c,s)+g.template det<false>(x,v,nullptr);};
 if(seed<0){
  #pragma omp parallel for
  for(int i=0;i<count;i++)stats[i]=value(out+i*n*D);
  return;
 }
"""+w+"""
extern "C" void simulate(int n,double r,double*p,double*c,double*s,double*v,int seed,int chains,int burn,int thin,int count,double*out,double*stats){
 (n==14?generate<3>:generate<2>)(n,r,p,c,s,v,seed,chains,burn,thin,count,out,stats);
}
"""
Path('nodes/native.cpp').write_text(source)
# Fused proposal evaluator. Share the radial pass and the four local moments
# with the amplitude. Only the second backflow evaluation needs new phases.
fast=source.replace('const double*sp) const {','const double*sp,const double*node,double*pos) const {')
fast=fast.replace('y[D*j+h]-=e;','y[D*j+h]-=e;pos[D*i+h]+=node[b]*e;pos[D*j+h]-=node[b]*e;')
fast=fast.replace('  return J;',"""
  for(int i=0;i<n;i++) for(int h=0;h<D;h++){
     pos[D*i+h]+=y[D*i+h];
     for(int l=0;l<4;l++)for(int b=0;b<2;b++)pos[D*i+h]+=node[2+2*l+b]*z[i][l][b][h];
     ph[i][h][0]=polar(1.,k*y[D*i+h]);
  }
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double t=0,s[D];
    for(int h=0;h<D;h++){
      C w=ph[i][h][0]*conj(ph[j][h][0]);double v=1-w.real();
      t+=v*(1+v*(1./6+v*(2./45)));s[h]=w.imag()*(1+v*(1./3+v*(2./15)))/k;
    }
    int b=(i<u)!=(j<u);
    double a=node[10+b]*exp(-t/sq(k*.68))+node[12+b]*exp(-t/sq(k*.95));
    for(int h=0;h<D;h++){pos[D*i+h]+=s[h]*a;pos[D*j+h]-=s[h]*a;}
  }
  return J;""")
fast=fast.replace('  for(int stage=0;stage<(nested?3:1);stage++){','  if constexpr(trace)for(int stage=0;stage<(nested?3:1);stage++){')
fast=fast.replace('return g.val(x,D==3?8:6,c,s)+g.template det<false>(x,v,nullptr);','double pos[Ld]={}; double J=g.val(x,D==3?8:6,c,s,v,pos);return J+g.template det<false>(pos,v,nullptr);')
Path('nodes/fused.cpp').write_text(fast)
