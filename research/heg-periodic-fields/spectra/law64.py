"""Test the cubic response ansatz with 64-electron occupations, pooled by reflection."""
from spin import *
import field
from cells import a
def run(id):
    n=64;B=2*np.pi*np.linalg.inv((8*a).T)
    y=bank('f'+id)
    idx=np.array([r for r in grid if tuple(r)>(0,0) and np.linalg.norm(r@B)<9],np.int32)
    k=idx@B;l=np.linalg.norm(k,axis=1)
    z=np.array(list(product(range(7),range(-6,7))))+[.5,0]
    occ=z[np.argsort(np.round(np.sum((z@B)**2,axis=1),10),kind='stable')[:16]]
    dif=np.r_[occ,-occ];d=np.rint(dif[:,None]-dif[None]).astype(int).reshape(-1,2)
    from collections import Counter
    counts=Counter(map(tuple,d))
    s0=np.array([1-counts[tuple(h)]/32 for h in idx])
    v=-2/n*W(l)*np.sin(2*(np.angle(k[:,0]+1j*k[:,1])+np.pi/6))
    q0=(s0-1)@v;assert abs(q0-field.free(2).imag)<1.e-10
    phases=np.ascontiguousarray(y[:,:,7:].reshape(-1,n,2)@B.T)
    S=np.empty((len(phases),len(idx)));lim=int(abs(idx).max())
    libf.spinwaves(len(phases),n,len(idx),lim,idx.ctypes.data,phases.ctypes.data,S.ctypes.data)
    data=np.load(cache/('form'+id+'.npz'))
    u=data['odd'][:,:,0];w=data['even'][:,:,0];x=u*w
    q=(data['odd'][:,:,4]*w+data['even'][:,:,4]*u)/128
    assert abs(((S-1)@v).mean()-q.mean())<4.e-5
    masks=np.array([(l>=i)&(l<j) for i,j in zip(bins,bins[1:])])
    F=(masks*v)@(s0-1)
    a1=(S@masks.T/(masks@s0)).reshape(*y.shape[:2],-1).mean(1)
    zm=(S-1)@(masks*v).T
    obs=(zm.reshape(*y.shape[:2],-1)*x[:,:,None]).mean(1)
    out=dict(free=q0,freeBins=F,bins=summary(obs)[:,0],observed=err(leave(q*x)),measured=err(leave(q*x)/q0),ratios=summary(a1)[:,0])
    R=np.stack([leave(t) for t in a1.T],1)
    for p in [1,2,3,4]:
        pred=(R**p)@F
        out[str(p)]=dict(predicted=err(pred/q0),residual=err((leave(q*x)-pred)/q0))
    save('law'+id,out);print(id,out['measured'],out['3'],flush=True)
if __name__=='__main__':
    for name in ['F32','F30','F31','F33']:run(name)
