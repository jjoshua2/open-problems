import sys, ctypes as ct
sys.path.insert(0,'.')
from sampler import Gas,lib,np,time
from validate import rhat
import json
paths={(37,10):'3710',(57,10):'57p10',(74,10):'74b10',(74,20):'74b20',(114,10):'114b10',(113,10):'113p10'}
big=ct.CDLL('./return/large.so')
big.sample.argtypes=lib.sample.argtypes
big.sample.restype=None
class Large:
 def __init__(self,n,r):
    self.n=n;self.r=r;self.u=n if n%2 else n//2;self.d=2;self.L=(n*np.pi)**.5
    self.name=paths[n,r];z=np.load(f'../muse/{self.name}.npz')
    assert not np.any(z['ps']) and not np.any(z['w']) and z['cutoff']<=self.L*r/2
    self.p=np.concatenate([z[k] for k in ('u_par','u_anti','eta_par','eta_anti')]+[z['p'],[z['cutoff']]]).astype(float)
    assert self.p.size==41
 def draw(self,seed=151000,chains=24,burn=600,count=512,thin=3,x=None):
    if x is not None: x=np.ascontiguousarray(x,dtype=float).reshape(-1,self.n*2);chains=len(x)
    out=np.empty((chains,count,7+self.n*2) if x is None else (chains,6+self.n*2))
    step=.21*(30/self.r)**.25*(14/self.n)**.15
    big.sample(2,self.n,self.u,self.r,self.p.ctypes.data,seed,chains,burn,count,thin,step,None if x is None else x.ctypes.data,out.ctypes.data,None,None)
    return out
if __name__=='__main__':
 for item in sys.argv[1:]:
    g=Large(*map(int,item.split('_')));t=time.time()
    y=g.draw()
    np.save('../banks/full'+item,y)
    e=y[:,:,5].mean(1)
    print(item,round(time.time()-t,1),e.mean(),e.std(ddof=1)/np.sqrt(len(e)),y[:,-1,6].min(),rhat(y[:,:,0]),rhat(y[:,:,5]),flush=True)
