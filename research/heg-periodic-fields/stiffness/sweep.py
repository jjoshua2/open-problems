"""Matched SJB parents using two saved transfer shapes in scaled coordinates."""
import sys, json,numpy as np,ctypes as ct
from pathlib import Path
sys.path.insert(0,'melt')
from draw import targets,descr,rh,evaluator
cache=Path('../banks');out=Path('stiffness/data')
weights=json.loads(Path('return/weights.json').read_text())
def base(n,r):
    def saved(n,r):return np.array(weights['%d_%d'%(n,r)]['base'])
    t=saved(74,20);b=saved(74,10)
    j=np.tile(np.r_[3,np.arange(5,12)],2)
    w1=b[:16]*10.**j/np.sqrt(10);w2=t[:16]*20.**j/np.sqrt(20)
    u=(w1+(w2-w1)*(np.sqrt(r)-np.sqrt(10))/(np.sqrt(20)-np.sqrt(10)))*np.sqrt(r)/float(r)**j
    bf=t[16:32]*(20./r)**np.tile(np.arange(3,11),2)
    if n in (58,90,98):
        t0=(1/np.sqrt(n)-1/np.sqrt(74))/(1/np.sqrt(114)-1/np.sqrt(74))
        p=(b[32:40]*(1-t0)+saved(114,10)[32:40]*t0)*np.sqrt(r/10)
    else:p=saved(n,10)[32:40]*np.sqrt(r/10)
    return np.r_[u,bf,p,r*t[-1]/20]
def run(item,repeat=False):
    n,r=map(int,item.split('_'));b=base(n,r)
    seed=12700000+n*100+r
    if repeat:seed+=220000
    steps=1024 if n<100 else 768
    h=(16,steps);thin=6;burn=2304
    if repeat:h=(24,1024);steps=1024;burn=3200
    name=("rep" if repeat else "bare")+item
    y=np.empty((*h,7+n*2))
    step=.21*(30/r)**.25*(14/n)**.15
    targets.native.sample(2,n,n//2,r,b.ctypes.data,seed,h[0],burn,steps,thin,step,None,y.ctypes.data,None,None)
    p=dict(base=b,coeff=np.zeros(21))
    fn=evaluator.make(n,r)
    err=max(abs(fn(p,x[7:]*r)[1]-x[0]) for x in y[:,0])
    assert err<1.e-6,err
    np.save(cache/name,y)
    v=dict(params=b.tolist(),seed=seed,chains=h,burn=burn,thin=thin,step=step,accept=y[:,-1,6].mean(),logrh=rh(y[:,:,0]),energy=descr(y[:,:,5]),err=err)
    print(item,v['accept'],v['logrh'],v['energy'],flush=True)
    (out/(name+'.json')).write_text(json.dumps(v,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:run(item.removeprefix("rep"),item.startswith("rep"))
