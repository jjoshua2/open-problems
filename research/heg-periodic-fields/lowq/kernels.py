"""Additional radial fields and polarization of a quadratic contraction into its exact cross terms."""
from guide_transfer import *
import subprocess
def compile_radial():
    s=Path('spectra/radial.cpp').read_text()
    target='f[id]=v;df[id++]=v*dv;'
    assert s.count(target)==1
    s=s.replace(target,'''double grad=v*dv;
            // b=-2 for r^2 Gaussian, -3 for hG+hR, -4 to -6 for hP mixed with hG,hR,hG13
            if(b<=-2){
               if(b==-2||b==-3||b==-5){
                  double a=2*e.t+(b==-3?1.:0.);grad=a*grad+2*v;v*=a;
               }
               if(b<=-4){
                  double r=sqrt(2*e.t+eps*eps),u=1/(1+2.5*r),p=sq(3.5*u)/r;
                  grad-=p*(1/(r*r)+5*u/r);v+=p;
               }
            }
            f[id]=v;df[id++]=grad;''')
    subprocess.run('g++ -Ispectra -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno -x c++ - -o lowq/radial.so'.split(),input=s,text=True,check=True)
def read(k):return json.loads((dst/(k+'.json')).read_text())
def setup_case(id):
    a=initcase(id)
    obj=ct.CDLL('./lowq/radial.so');obj.radial.argtypes=rad.radial.argtypes;obj.radial.restype=None
    opt={'P05':[2.5,0,.05,0],'P15':[2.5,0,.15,0],'P30':[2.5,0,.30,0],'P50':[2.5,0,.50,0],'D45':[2.5,1.5,.45,0],
         'R':[-2,1.,0,0],'G13':[-1,1.3,0,0],'GR':[-3,1.,0,0],'GP':[-4,1.,.3,0],'RP':[-5,1.,.3,0],'G13P':[-6,1.3,.3,0],
         'R95':[-2,.95,0,0],'R12':[-2,1.2,0,0]}
    spec=np.array(list(opt.values()),float);a.names=[str(i) for i in range(30)]+['G']+list(opt)+['C'+str(i) for i in range(len(a.C))]
    a.idx={v:i for i,v in enumerate(a.names)};a.col=31+len(opt)
    a.cols=list(range(31))+[a.raw['P05'],None,a.raw['P30'],a.raw['P50'],a.raw['D45']]+[None]*8+list(a.C)
    def convert(t):
        return np.array([0. if j is None else t[j] for j in a.cols])
    def back(t):
        v=np.zeros(a.size)
        for i,j in enumerate(a.cols):
            if j is not None:v[j]=t[i]
            else:assert t[i]==0
        return v
    a.convert=convert;a.back=back;a.t=convert(a.t);a.size=len(a.names)
    def source(x):
        d,n=a.d,a.n;x=np.ascontiguousarray(x.reshape(-1,n*d),float)
        y=np.empty((len(x),a.nb*2,n*d+1));modes.channels(d,n,len(x),len(a.F),a.nb,a.k,a.F.ctypes.data,x.ctypes.data,y.ctypes.data)
        z=np.empty((len(x),len(opt),n*d+1));obj.radial(d,n,len(x),len(opt),spec.ctypes.data,x.ctypes.data,z.ctypes.data)
        Y=np.concatenate([channel(x,d,n,False),z,y[:,:a.nb]],1)
        for name,u,v in [('GR','G','R'),('GP','G','P30'),('RP','R','P30'),('G13P','G13','P30')]:
            Y[:,a.idx[name]]=(Y[:,a.idx[name]]-Y[:,a.idx[u]]-Y[:,a.idx[v]])/2
        return Y
    a.source=source;return a
def cache_data(id):
    a=setup_case(id);y=bank(a.tag)
    x=y[:,:,7:].reshape(-1,a.n*a.d)
    u=np.random.default_rng(903).normal(size=x.shape[1]);eps=1.e-5
    d=a.source(np.array([x[0],x[0]-eps*u,x[0]+eps*u]))
    diff=max(abs((d[2,:,0]-d[1,:,0])/(2*eps)-d[0,:,1:]@u))
    assert diff<1.e-5
    Q=np.lib.format.open_memmap(cache/('projQ'+id+'.npy'),mode='w+',dtype=float,shape=(len(x),a.size,a.size))
    F=np.empty((len(x),a.size));K=5.e5/a.n/a.r**2
    for i in range(0,len(x),72):
        t=a.source(x[i:i+72]);F[i:i+72]=t[:,:,0];g=t[:,:,1:];Q[i:i+72]=K*(g@g.transpose(0,2,1))
    Q.flush();np.save(cache/('projF'+id),F)
    print(id,diff,flush=True);write('cols'+id,dict(fd=diff,names=a.names,bands=a.bands))
def samples(a):
    e=bank(a.tag)[:,:,5]
    return e,bank('projF'+a.id).reshape(*e.shape,-1),bank('projQ'+a.id).reshape(*e.shape,a.size,a.size)
if __name__=='__main__':
    compile_radial()
    for id in ['B90','S74','S114']:cache_data(id)
