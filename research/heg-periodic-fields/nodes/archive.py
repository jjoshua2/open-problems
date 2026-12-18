"""Compare with the angular checkpoints, keeping the original determinant in the amplitude identity."""
from stable import *
from theory import features
def compare(item):
    g=Gas(*map(int,item.split('_')))
    x=np.load(cache/f'nwalk{item}.npy')[:,::4].copy()
    h=x.shape[:2]
    a=np.load(cache/f'stable{item}.npy').reshape(64,1536,-1)[:,::4].reshape(-1,58)
    d=features(g,x,True)[:,0]-layer(g,getj(g),6,x)[:,np.r_[0,2:54]]
    logw=2*(d[:,0]-a[:,3])
    w=np.exp(logw-logw.max())
    b=a[:,1]+5e5/g.n/g.r**2*(d[:,1:]**2).sum(1)
    gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(w),a[:,0]],1).reshape(*h,2))
    z=dict(gain=gain,ess=w.mean()**2/(w*w).mean(),share=w.reshape(h).sum(1).max()/w.sum(),checkpoint=g.path)
    print(item,z,flush=True)
    store('archive'+item,z)
if __name__=='__main__':
    for q in sys.argv[1:]:compare(q)
