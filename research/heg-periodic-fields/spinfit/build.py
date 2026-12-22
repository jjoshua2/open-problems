"""Extend the published kernel. Angular torus derivatives are shared between displacement and amplitude."""
from pathlib import Path
env={};exec(Path('spectra/native.py').read_text().rsplit('exec(code,d)',1)[0],env)
d=env['d'];code=env['code'].replace('spectra/{name}.so','spinfit/{name}.so')
head=d['head'];ix=head.rindex('template<int D> double correction')
head=head[:ix]+Path('spinfit/fused.h').read_text()+head[ix:]
ix=head.rindex(' double h=1/sqrt(1+v*v),norm=0;')
d['head']=head[:ix]+"""
 spectra_terms<D>(n,L,x,p+36,v,g1,r,full);
 double h,j,norm=0,val=saturate(v,int(p[36]),h,j);
 for(int i=0;i<n*D;i++){double z=g1[i]+p[31]*g2[i]+p[32]*g3[i];g[i]+=h*z;norm+=z*z;}
 if(full)lap+=(r+p[31]*s+p[32]*t)*h+j*norm;
 return y+val;
}
"""
# Differentiate the pair displacement h=s f(t) at the original coordinates.
# Jacobian = f H_t + f' ss^T. The full trace includes both ends of each bond.
field=env['field']
body=field[field.index(' double G[128]'):field.index('   E.emplace_back()')]
body=body.replace('double value=0.,k=','double k=').replace('G[128][D]={},A[128][D][D]={},','')
d['bf']+="""
 if(add[124]!=0.){
   double alpha=add[124],b0=add[125],cut=add[126],eps=add[127];bool full=true;
"""+body+"""
   if(b0<0){f=exp(-2*T);a1=-2;a2=4;}
   for(int a=0;a<D;a++){
      int I=i*D+a,K=j*D+a;
      double shift=alpha*f*u[a];
      double tr=2*alpha*f*(r[a]+2*a1*v[a]*u[a]+u[a]*(a2*norm+a1*div));
      y[I]+=shift;y[K]-=shift;B[I]+=tr;B[K]-=tr;
      for(int b=0;b<D;b++){
        double z=alpha*f*((a==b?v[a]:0.)+a1*u[a]*u[b]);
        A[I][i*D+b]+=z;A[I][j*D+b]-=z;A[K][i*D+b]-=z;A[K][j*D+b]+=z;
      }
   }
  }
 }
"""
exec(code,d)
