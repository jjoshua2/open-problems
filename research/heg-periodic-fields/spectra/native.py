"""Reuse J's exact dipole trace, inserting first and second radial derivatives for a Padé field."""
from pathlib import Path
env={};exec(Path('joint/native.py').read_text().split('exec(code,d)')[0],env)
d=env['d'];code=env['code'].replace('joint/{name}.so','spectra/{name}.so')
field=Path('joint/gaussian.h').read_text().replace('t6field(int n,','padefield(double b0,double cut,double eps,int n,')
field=field.replace('double f=exp(-2*t/(k*k));','''double T=t/(k*k),R=sqrt(2*T+eps*eps),p0=b0/(1+b0*R);
   double f=(1+b0)*(1+b0)/((1+b0*R)*(1+b0*R)*R);
   if(cut!=0)f*=exp(-2*T/(cut*cut));
   double a1=-2*p0/R-1/(R*R)-(cut==0?0:2/(cut*cut));
   double a2=a1*a1+2/(R*R*R*R)+2*p0*(p0+1/R)/(R*R);''')
field=field.replace('-4*v[a]*u[a]+u[a]*(4*norm-2*div)','+2*a1*v[a]*u[a]+u[a]*(a2*norm+a1*div)').replace('-2*u[a]*u[b]','+a1*u[a]*u[b]')
d['head']=d['head'].replace('double correction(', 'double baseline(')+field+"""
template<int D> double correction(int n,double L,bool tri,const double*x,const double*p,double*g,double&lap,bool full){
 double y=baseline<D>(n,L,tri,x,p,g,lap,full);p+=87;
 if(p[32]==0.)return y;
 double g1[384]={},g2[384]={},g3[384]={},r=0.,s=0.,t=0.;
 double v=raw_block<D>(n,L,tri,x,p,g1,r,full);
 v+=p[31]*t6field<D>(n,L,x,g2,s,full);
 v+=p[32]*padefield<D>(p[33],p[34],p[35],n,L,x,g3,t,full);
 double h=1/sqrt(1+v*v),norm=0;
 for(int i=0;i<n*D;i++){double z=g1[i]+p[31]*g2[i]+p[32]*g3[i];g[i]+=h*z;norm+=z*z;}
 if(full)lap+=(r+p[31]*s+p[32]*t)*h-v*h*h*h*norm;
 return y+asinh(v);
}
"""
exec(code,d)
