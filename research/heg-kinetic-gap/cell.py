"""Cells, samplers and local quantities for the rs 10 kinetic check.

Run with HEG pointing at research/heg-periodic-fields of a disposable checkout of
branch heg-periodic-fields (98e6197) after setup.sh has restored and built it.
"""
import os,sys,json,ctypes as ct
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
heg=Path(os.environ['HEG']).resolve()
os.chdir(heg)
sys.path[:0]=[str(heg/'wave'),str(heg)]
sys.argv,argv=sys.argv[:1],sys.argv
from energy import init,layer,packed,draw,rh,se          # noqa: E402
sys.argv=argv
from evaluator import make                               # noqa: E402
lib=ct.CDLL(str(heg/'gapwalk.so'))
I,R,P=ct.c_int,ct.c_double,ct.c_void_p
lib.gapwalk.argtypes=[I,I,R,P,I,P,P]+[I]*6+[R]*4+[I,I,R]+[P]*3
lib.gaplogs.argtypes=[I,I,R,P,I,P,P,I,P,P]
lib.gapwalk.restype=lib.gaplogs.restype=None

class Cell:
    """joint=True is the state of the wave notes, joint=False the bare transferred base."""
    def __init__(self,n,joint=True):
        self.g,c,self.order,_=init(f'{n}_10')
        self.c=np.ascontiguousarray(c if joint else c*0.,dtype=float)
        self.n=n;self.h=2*n;self.L=self.g.L;self.K=5e5/n/self.g.r**2
        self.trial=packed(self.g,self.c,self.order)
        self.args=[n,self.g.u,float(self.g.r),self.g.p.ctypes.data,self.order,self.c.ctypes.data,self.trial.ctypes.data]
    def log(self,x):
        x=np.ascontiguousarray(x,dtype=float).reshape(-1,self.h);v=np.empty(len(x))
        lib.gaplogs(*self.args,len(x),x.ctypes.data,v.ctypes.data)
        return v
    def walk(self,mode,seed,x,count,burn=0,moves=None,s1=1.,sall=.05,pall=.1,guide=0.,small=8,mala=0):
        x=np.array(x,dtype=float,order='C').reshape(-1,self.h)
        out=np.empty((len(x),count,self.h));stat=np.empty((len(x),4))
        lib.gapwalk(*self.args,mode,seed,len(x),burn,count,moves or self.n,s1,sall,pall,guide,small,mala,.21*3**.25*(14/self.n)**.15,x.ctypes.data,out.ctypes.data,stat.ctypes.data)
        return out,stat.mean(0)
    def local(self,x):
        """log, local energy, potential, q=|grad log psi|^2, laplacian of log psi, sign."""
        x=np.ascontiguousarray(x,dtype=float);s=x.shape[:-1];res=[]
        for a in np.array_split(x.reshape(-1,self.h),max(1,x.size//self.h//4096)):
            b=self.g.draw(x=a);z=layer(self.g,self.c,self.order,a)
            G=b[:,6:]+z[:,2:];q=(G*G).sum(1);lap=b[:,2]+z[:,1]
            V=1e6/self.n/self.g.r*b[:,4]
            res.append(np.stack([b[:,0]+z[:,0],V-self.K*(lap+q),V,q,lap,b[:,1]],1))
        return np.concatenate(res).reshape(*s,6)
    def start(self,chains,seed):
        """Half uniform, half compressed, like the original banks."""
        rng=np.random.default_rng(seed)
        x=self.L*(rng.random((chains,self.h))-.5)
        x[1::2]*=.14
        return x

def ratio(w,a):
    """Weighted mean with delete-one-chain error. Arrays are (chains,frames)."""
    w,a=np.broadcast_arrays(w,a)
    A,B=(w*a).sum(1),w.sum(1);n=len(A)
    jk=(A.sum()-A)/(B.sum()-B)
    return [float(A.sum()/B.sum()),float(jk.std()*np.sqrt(n-1))]
def save(name,d):
    (here/'data').mkdir(exist_ok=True)
    (here/'data'/(name+'.json')).write_text(json.dumps(d,indent=1)+'\n')
