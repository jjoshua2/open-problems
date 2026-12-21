"""Rerun directly with uniform and jittered two-sublattice BCC initializations."""
from confirm54 import *
def run(s,t,seed):
    r=90;n=54
    p=state54.weights(r,s);q=state54.weights(r,t)
    h=(24,1152);z=np.empty((*h,7+3*n))
    step=.18*(30/r)**.24*(14/n)**.10
    alt=ct.CDLL('./origins/initial3.so');alt.sample.argtypes=lib.sample.argtypes;alt.sample.restype=None
    alt.sample(3,n,n//2,r,p.ctypes.data,seed,h[0],4200,h[1],7,step,None,z.ctypes.data,None,None)
    res=dict(seed=seed,state=s,other=t,draw=stats(z),repeat=repeats(z),paired=compare(p,q,n,r,z),
        bcc=stats(z[::2]),random=stats(z[1::2]))
    print(s,res,flush=True)
    np.save(cache/('restart'+s),z)
    return res
if __name__=='__main__':
    d={}
    for s,t,seed in [('second','post',32100000),('post','second',32200000)]:
        d[s]=run(s,t,seed)
        (dest/'restart.json').write_text(json.dumps(d,indent=1))
