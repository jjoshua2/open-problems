"""Reuse wave's tested amplitude and symmetric walk, excluding its determinant."""
from pathlib import Path
s=Path('wave/fast.cpp').read_text()
j=s[:s.index('template<int D> void batch')]
j=j[:j.index('  for(int off:{0,u})')]+j[j.index('  if(order==8)J+=res'):]
w=s[s.index(' constexpr int h=42;'):s.index('// Fixed symmetric')]
w=w.replace('constexpr int h=42;', 'int h=n*D;').replace('.3*cbrt(4*pi/3)', '.3*(D==3?cbrt(4*pi/3):sqrt(pi))').replace('array<double,h>', 'array<double,Ld>').replace('for(auto &a:x[i])a=', 'for(int j=0;j<h;j++)x[i][j]=').replace('double y[h]', 'double y[Ld]').replace('copy(y,y+h','copy(y,y+h').replace('g.val(x[i].data(),o,c,s)','value(x[i].data())').replace('g.val(y,o,c,s)','value(y)').replace('copy(x[i].begin(),x[i].end(),','copy(x[i].begin(),x[i].begin()+h,')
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
