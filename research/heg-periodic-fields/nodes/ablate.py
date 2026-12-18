"""Do the second field and extra shells still help conditional on the other terms?"""
from stable import *
def screen(item):
    g=Gas(*map(int,item.split('_')))
    v=weights(item)
    versions=dict(bf_refit=weights(item,'iter'),pair_refit=weights(item,'pair'),no_agp=np.r_[v[:14],0.,0.,0.],one=np.r_[v[:14],-.03,0.,0.])
    x=np.load(cache/f'nwalk{item}.npy')[:,::4].copy()
    h=x.shape[:2];a=np.load(cache/f'stable{item}.npy').reshape(64,1536,-1)[:,::4].reshape(-1,6+g.n*g.d)
    e=a[:,0];G=a[:,6:];K=5e5/g.n/g.r**2
    z=det(g,x,[v]+list(versions.values()))
    out={}
    for i,k in enumerate(versions,1):
        u=z[:,i,3:]-z[:,0,3:]
        b=e-K*(z[:,i,2]-z[:,0,2]+((2*G+u)*u).sum(1))
        w=np.exp(2*(z[:,i,0]-z[:,0,0]))
        gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
        out[k]=dict(gain=gain,ess=w.mean()**2/(w*w).mean(),share=w.reshape(h).sum(1).max()/w.sum())
    print(item,[(k,np.round([*t['gain'],t['ess']],3).tolist()) for k,t in out.items()],flush=True)
    store('ablate'+item,out)
if __name__=='__main__':
    for item in sys.argv[1:]:screen(item)
