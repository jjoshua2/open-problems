"""General triangular N64 engine. The half twist is shared by all spin sectors."""
from pathlib import Path
import subprocess
def build():
    d={};exec(Path('response/build.py').read_text().split('exec(code,')[0],d)
    head=d['head'].replace('i<n/2','i<up').replace('j<n/2','j<up')
    head='static thread_local int up;\n'+head
    s=Path('lattice/fermion.cpp').read_text().replace('#include "periodic.h"','#include "periodic.h"\n'+head).replace('M=32','M=64')
    s=s.replace('m(size/2),r(R),p(P),site(X){}','m(int(P[99])),r(R),p(P),site(X){up=m;}\n bool full=true;double A0[128][128],B0[128];')
    s=s.replace('double A[M][M],','int off=spin?up:0,m=spin?n-up:up;if(!m)return 0.;\n    double DD[M][M][3],A[M][M],')
    s=s.replace('i+spin*m','i+off').replace('j+spin*m','j+off').replace('site+(j/2)*D','site+off+(j/2)*D')
    s=s.replace('A[i][j]=c;','''if(full)for(int b=0;b<3;b++){
             double m2=w[b/2]*w[(b+1)/2];
             DD[i][j][b]=-c*m2;DD[i][j+1][b]=-s*m2;
           }
           A[i][j]=c;''')
    s=s.replace('A[i][j]=q[i][j]=0.;','A[i][j]=q[i][j]=0.;if(full)fill_n(DD[i][j],3,0.);')
    s=s.replace('A[i][j]=f*w;', '''if(full)for(int t=0;t<3;t++)DD[i][j][t]=f*((t==1?0:2*b-a*w)+(4*c-4*a*b+a*a*w)*v[t/2]*v[(t+1)/2]);
          A[i][j]=f*w;''')
    i=s.index('    for(int i=0;i<m;i++){\n       auto u=')
    j=s.index('    return logabs;',i)
    s=s[:i]+"""
    double F[128][64],gy[128];
    for(int i=0;i<m;i++)for(int b=0;b<2;b++){
       auto f=F[2*i+b];int id=2*(i+off)+b;
       if(full){
          fill_n(f,m,0.);
          for(int k=0;k<m;k++)for(int l=0;l<m;l++)f[l]+=d[i][k][b]*I[k][l];
       }else{f[i]=0;for(int k=0;k<m;k++)f[i]+=d[i][k][b]*I[k][i];}
       gy[2*i+b]=f[i];
       for(int l=0;l<128;l++)g[l]+=f[i]*A0[id][l];
       if(full)lap+=f[i]*B0[id];
    }
    if(full)for(int i=0;i<m;i++)for(int b=0;b<2;b++)
      for(int j=0;j<=i;j++)for(int c=0;c<2;c++){
        double z=-F[2*i+b][j]*F[2*j+c][i];
        if(i==j)for(int l=0;l<m;l++)z+=DD[i][l][b+c]*I[l][i];
        double dot=0;
        for(int l=0;l<128;l++)dot+=A0[2*(i+off)+b][l]*A0[2*(j+off)+c][l];
        lap+=(i==j?1.:2.)*dot*z;
      }
"""+s[j:]
    i=s.index('    double z=det(');j=s.index('    for(int i=0;i<n;i++)for(int j=0;j<i;j++){',i)
    s=s[:i]+Path('competition/tri_fields.h').read_text()+s[j:]
    s=s.replace('    return z;\n }\n void chain','    return z+correction<D>(n,L,true,x,p+19,g,lap,full);\n }\n void chain')
    s=s.replace('    double g[H],q[H]', '    full=false;double g[H],q[H]').replace('          double g2=0;', '          full=true;l=eval(x,g,lap,sign);full=false;double g2=0;')
    s=s.replace(' Model<D> m(n,r,p,site);int h=n*D;', ' int h=n*D;').replace(' for(int i=0;i<rows;i++){',' for(int i=0;i<rows;i++){Model<D> m(n,r,p,site);')
    s=s.replace('(d==3?many<3>:many<2>)','if(d==2&&n==64)many<2>')
    s=s.replace("(2*m.k+1)*(h+1)","25*(h+1)")
    s=s.replace('int mode=uni(rng)<.08?1:0;', 'int mode=up>0&&up<n&&uni(rng)<.10?2:(uni(rng)<.08?1:0);')
    s=s.replace('double la,sg,lv=eval','if(mode==2){copy_n(x,h,y);int a=int(up*uni(rng)),b=up+int((n-up)*uni(rng));for(int k=0;k<D;k++)swap(y[a*D+k],y[b*D+k]);}\n       double la,sg,lv=eval')
    subprocess.run('g++ -Ilattice -std=c++17 -O3 -march=native -fno-math-errno -shared -fPIC -fopenmp -x c++ - -o competition/tri.so'.split(),input=s,text=True,check=True)
if __name__=='__main__':build()
