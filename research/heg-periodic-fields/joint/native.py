"""Build native square and cube kernels, optionally adding the original Gc backflow at x."""
from pathlib import Path
d={};exec(Path('response/build.py').read_text().split('exec(code,')[0],d)
code=d['code'];a=code.index('def inject(');b=code.index("d={};exec(Path('origins")
code=code[:a]+code[b:]
z=d['z'].replace('extra_block','raw_block')
z=z[:z.index(' double scale=2.')] + """
 for(int a=0;a<n*D;a++)g[a]+=G[a]*inv;
 if(full)lap+=trace*inv*inv;
 return v;
}
"""
d['head']=d['head'].replace('double correction(', 'double earlier(')+z+Path('joint/gaussian.h').read_text()+"""
template<int D> double correction(int n,double L,bool tri,const double*x,const double*p,double*g,double&lap,bool full){
 double y=earlier<D>(n,L,tri,x,p,g,lap,full);p+=54;
 if(p[30]==0.)return y;
 double grad[384]={},f[384]={},t=0.,r=0.,b=p[30];
 double v=b*t6field<D>(n,L,x,grad,t,full)+raw_block<D>(n,L,tri,x,p,f,r,full);
 double h=1/sqrt(1+v*v),norm=0;
 for(int a=0;a<D*n;a++){double z=b*grad[a]+f[a];g[a]+=h*z;norm+=z*z;}
 if(full)lap+=(b*t+r)*h-v*h*h*h*norm;
 return y+asinh(v);
}
"""
# Reuse the 31-slot raw block. Its offset = N times the offset per particle.
# Store Gaussian scale in slot 31.
d['head']=d['head'].replace('if(p[30]==0.)return y;', 'if(p[31]==0.)return y;').replace('r=0.,b=p[30];','r=0.,b=p[31];')
bf="""
 if(add[86]!=0.)for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   double d[D],z=0;
   for(int t=0;t<D;t++){double v=x[D*i+t]-x[D*j+t];d[t]=v-L*nearbyint(v/L);z+=d[t]*d[t];}
   double t=z/9;if(t>=1)continue;
   double a=1-t,b=t-2./(D+1),w=add[86]/3;
   double F=w*a*a*a*b,Q=2*w*a*a*(a-3*b)/9,R=4*w*6*a*(b-a)/81;
   for(int h=0;h<D;h++){
      int I=i*D+h,K=j*D+h;double l=2*(R*z+(D+2)*Q)*d[h];
      y[I]+=F*d[h];y[K]-=F*d[h];B[I]+=l;B[K]-=l;
      for(int a=0;a<D;a++){double u=(h==a?F:0)+Q*d[h]*d[a];
       A[I][i*D+a]+=u;A[I][j*D+a]-=u;A[K][i*D+a]-=u;A[K][j*D+a]+=u;}
   }
 }
"""
d['bf']=bf
code=code.replace('response/{name}.so','joint/{name}.so').replace('    cmd=',"""    assert s.count(' for(int off:{0,u})')==1
    s=s.replace(' for(int off:{0,u})',bf+' for(int off:{0,u})')
    cmd=""")
exec(code,d)
