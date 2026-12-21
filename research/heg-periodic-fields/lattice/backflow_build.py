"""Reuse the periodic kernel for the twisted plane wave state. Evaluate Hessians only at saves."""
from pathlib import Path
import subprocess
src=Path('lattice/fermion.cpp').read_text()
src=src.replace(' double det(',''' double A0[128][128],B0[128],gy[128];bool full=true;
 double det(''')
a=src.index('    for(int i=0;i<m;i++){\n       auto u=')
b=src.index('    return logabs;',a)
src=src[:a]+'''
    double F[64][32];
    for(int i=0;i<m;i++)for(int b=0;b<2;b++){
        int id=2*i+b;auto f=F[id];fill_n(f,m,0.);
        if(full){
           for(int t=0;t<m;t++)for(int j=0;j<m;j++)f[j]+=d[i][t][b]*I[t][j];
        }else for(int t=0;t<m;t++)f[i]+=d[i][t][b]*I[t][i];
        gy[id+spin*64]=f[i];
    }
    if(full)for(int i=0;i<m;i++)for(int a=0;a<2;a++){
        int ia=2*i+a,ind=ia+64*spin;lap+=gy[ind]*B0[ind];
        for(int j=0;j<=i;j++)for(int b=0;b<2;b++){
            int jb=j*2+b;double t=-F[ia][j]*F[jb][i];
            if(i==j)for(int l=0;l<m;l+=2){
               auto v=site+l;t-=v[a]*v[b]*(d[i][l+1][0]/v[0]*I[l][i]-d[i][l][0]/v[0]*I[l+1][i]);
            }
            double prod=0;
            for(int k=0;k<128;k++)prod+=A0[ind][k]*A0[jb+64*spin][k];
            lap+=(i==j?1.:2.)*t*prod;
        }
    }
'''+src[b:]
# kx is a half-integer multiple of 2pi/L, so the denominators above never vanish.
a=src.index('    double z=det(');b=src.index('    if(!sign)',a)
src=src[:a]+'''
    double moved[128];copy_n(x,h,moved);fill_n(B0,h,0.);
    for(int i=0;i<h;i++){fill_n(A0[i],h,0.);A0[i][i]=1.;}
    double rc=site[32];
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       double v[2];double t=sqrt(this->delta(x+2*i,x+2*j,v));if(t>=rc)continue;
       auto w=site+33+8*((i<m)!=(j<m));double P=0,Q=0,R=0;
       for(int l=7;l>=0;l--){R=R*t+2*Q;Q=Q*t+P;P=P*t+w[l];}
       double b=t-rc;
       R=b*(6*P+b*(6*Q+b*R));Q=b*b*(3*P+b*Q)/t;P*=b*b*b;
       for(int a=0;a<2;a++){
         int l=2*i+a,u=2*j+a;
         moved[l]+=P*v[a];moved[u]-=P*v[a];
         B0[l]+=2*(R+3*Q)*v[a];B0[u]-=2*(R+3*Q)*v[a];
         for(int b=0;b<2;b++){
            double w=(a==b?P:0)+Q*v[a]*v[b];
            A0[l][2*i+b]+=w;A0[u][2*j+b]+=w;A0[l][2*j+b]-=w;A0[u][2*i+b]-=w;
         }
       }
    }
    double z=det(moved,0,g,lap,sign,0);z+=det(moved,1,g,lap,sign,0);
    for(int i=0;i<h;i++)for(int j=0;j<h;j++)g[j]+=gy[i]*A0[i][j];
'''+src[b:]
src=src.replace('    int acc=0;', '    full=false;int acc=0;')
src=src.replace('          double g2=0;', '          full=true;l=eval(x,g,lap,sign);full=false;double g2=0;')
src=src.replace(' Model<D> m(n,r,p,site);int h=n*D;', ' int h=n*D;')
src=src.replace(' for(int i=0;i<rows;i++){',' for(int i=0;i<rows;i++){ Model<D> m(n,r,p,site);')
# Allocate thread-local matrix buffers once per worker.
src=src.replace('#pragma omp parallel for schedule(static)\n for(int i=0;i<rows;i++){ Model<D> m(n,r,p,site);',
'''#pragma omp parallel
 {Model<D> m(n,r,p,site);
 #pragma omp for schedule(static)
 for(int i=0;i<rows;i++){''')
src=src.replace('extern "C" void fermion','}\nextern "C" void fermion')
src=src.replace('(d==3?many<3>:many<2>)','if(d==2&&n==64)many<2>')
assert 'full=false;int' in src and 'full=true;l=' in src
subprocess.run('g++ -Ilattice -std=c++17 -march=native -fno-math-errno -O3 -shared -fPIC -fopenmp -x c++ - -o lattice/backflow.so'.split(),input=src,text=True,check=True)
