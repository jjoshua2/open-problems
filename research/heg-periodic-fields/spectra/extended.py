"""Compile the frozen 'all' spectra into the adaptive Fourier kernel, then directly sample."""
from pathlib import Path
import json
def build():
    # Symmetric shells, each independent +/- pair once. The trace is -2 k^2 times each centered density mode.
    blocks=[]
    for n in [74,114]:
        a=json.load(open(f'spectra/data/modelsS{n}.json'));w=a['models']['all']['t'][32:]
        lookup={l:w[j] for j,b in enumerate(a['bands']) for l in b}
        v=['{%d,%d,%.17g}'%(i,j,lookup[i*i+j*j]) for i in range(21) for j in range(-20,21) if (i,j)>(0,0) and i*i+j*j in lookup]
        blocks.append('if(n=='+str(n)+'){static const Wave f[]={'+','.join(v)+'};waves=f;nf=sizeof(f)/sizeof(Wave);}')
    s=Path('spectra/native.py').read_text().rsplit('exec(code,d)',1)[0]
    out={};exec(s,out);d=out['d'];code=out['code'].replace('spectra/{name}.so','spectra/extra{name}.so')
    insert="""
 if constexpr(D==2){
    struct Wave {int i,j;double w;};
    const Wave* waves=nullptr;int nf=0;
    """+''.join(blocks)+"""
    double k=2*M_PI/L;
    double cs[2][41][128],sn[2][41][128];
    for(int j=0;j<2;j++)for(int i=0;i<n;i++){
      double arg=k*x[i*2+j],c=cos(arg),s=sin(arg),a=1,b=0;
      for(int l=0;l<=20;l++){
        cs[j][20-l][i]=cs[j][20+l][i]=a;sn[j][20-l][i]=-b;sn[j][20+l][i]=b;
        double q=c*a-s*b;b=s*a+c*b;a=q;
      }
    }
    for(int l=0;l<nf;l++){
        auto e=waves[l];int h=e.i+20,j=e.j+20;double u[128],w[128],a=0,b=0;
        #pragma omp simd reduction(+:a,b)
        for(int i=0;i<n;i++){
            double c=cs[0][h][i],s=sn[0][h][i],d=cs[1][j][i],z=sn[1][j][i];
            a+=(u[i]=c*d-s*z);b+=(w[i]=c*z+s*d);
        }
        double val=e.w*((a*a+b*b)/n-1);
        v+=val;if(full)r-=2*k*k*(e.i*e.i+e.j*e.j)*val;
        for(int i=0;i<n;i++){
          double y=2*e.w*k*(u[i]*b-w[i]*a)/n;g1[2*i]+=y*e.i;g1[2*i+1]+=y*e.j;
        }
    }
 }
"""
    j=d['head'].rindex(' double h=1/sqrt(1+v*v),norm=0;')
    d['head']=d['head'][:j]+insert+d['head'][j:]
    exec(code.replace("make('cube',square(d['s'],69))",''),d)
if __name__=='__main__':build()
