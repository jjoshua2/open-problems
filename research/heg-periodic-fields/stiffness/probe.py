"""Uniform contraction probes on both sides. Counts are diagnostics on deliberately atypical inputs."""
from tangent import *
def probe(item):
    n,r=map(int,item.split('_'));D=json.loads((out/('validate'+item+'.json')).read_text())
    x=np.random.default_rng(2990000+n*100+r).uniform(-.5,.5,(1024,n*2))*np.sqrt(n*np.pi)
    def logs(x):
        T=np.empty((len(x),6+2*n))
        f=[]
        for key in ['original','adjusted']:
            p=np.array(D[key])
            targets.native.sample(2,n,n//2,r,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,T.ctypes.data,None,None)
            f.append(T[:,0].copy())
        return np.stack(f)
    y=logs(x);outcome={}
    for s in [.14,.5,.85]:
        v=2*(logs(x*s)-y)+n*2*np.log(s)
        assert np.isfinite(v).all()
        outcome[s]=dict(worst=v.max(1).tolist(),positive=(v>0).sum(1).tolist(),added=int(np.sum((v[0]<=0)&(v[1]>0))))
    print(item,outcome[.85],flush=True)
    return outcome
if __name__=='__main__':
    val={t:probe(t) for t in ['74_30','114_30','90_34','114_40']}
    (out/'probe.json').write_text(json.dumps(val,indent=1))
