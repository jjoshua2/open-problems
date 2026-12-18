"""Compression checks on uniform points and old joint-reference draws."""
from bands import *
class Candidate:
    def __init__(self,item):
        self.g,c,o,s=init(item)
        self.base=Fast(self.g,c,o,s)
        self.v=np.array(json.load(open(dest/f'bands{item}.json'))['models']['high'])
    def __call__(self,x):
        x=x.reshape(-1,self.g.n*2)
        q=np.concatenate([contract(fields2(self.g,t),self.v,1.5)[:,0] for t in chunks(x,256)])
        return self.base(x)+q
for item in ('74_10','74_20'):
    fn=Candidate(item);g=fn.g
    y=np.load(cache/f'wave{item}.npy')[:,::16,7:]
    a=compression(fn,y,731000)
    x=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,2*g.n))
    for name,f in [('original',fn.base),('band',fn)]:
        t=2*(f(.85*x)-f(x))+2*g.n*np.log(.85)
        a[name]=dict(positive=int((t>0).sum()),worst=t.max())
    print(item,a['ok'],a['original'],a['band'],flush=True)
    record('probe'+item,a)
