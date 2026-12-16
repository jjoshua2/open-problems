# SPDX-License-Identifier: Apache-2.0
"""Direct, on-policy, 958-parameter constrained stochastic reconfiguration."""
from first_modes import *
from first_obs import batch
import time
from sample26 import draw
@njit(cache=True,parallel=True)
def advance(par,x,width,seed,burn,count,thin):
    data=np.empty((len(x),count,26,2))
    rates=np.zeros((len(x),2))
    for i in prange(len(x)):
        np.random.seed(seed+i)
        y=x[i].copy()
        l=wave(y,par,1.,4.)[1]
        h=width[i]
        for t in range(burn+count*thin):
            z=(y+np.random.normal(0.,h,(26,2)))%1.
            ll=wave(z,par,1.,4.)[1]
            if np.log(np.random.random())<2*(ll-l):
                y,l=z,ll
                if t>=burn:rates[i,0]+=1
            if t%4==3:
                j,k=np.random.randint(13),13+np.random.randint(13)
                z=y.copy()
                z[j]=y[k]
                z[k]=y[j]
                ll=wave(z,par,1.,4.)[1]
                if np.log(np.random.random())<2*(ll-l):
                    y,l=z,ll
                    if t>=burn:rates[i,1]+=1
            if t>=burn and (t+1-burn)%thin==0:data[i,(t+1-burn)//thin-1]=y
    return data,rates/np.array([count*thin,count*thin/4])
def arrays(par):return [par[6],par[5],par[4],par[3],par[2][:8]]
def vector(par):return np.concatenate([a.ravel() for a in arrays(par)])
def assign(par,v):
    for a in arrays(par):
        a[:]=v[:a.size].reshape(a.shape)
        v=v[a.size:]
    assert not len(v)
    return par
def update(E,O,step):
    x=O-O.mean(0)
    sd=np.maximum(x.std(0),np.repeat([.05,.015,1.],[54,896,8]))
    z=x/sd
    rate=100 if step<16 else 60
    S=z.T@z/len(z)
    direction=-rate*26*np.linalg.solve(S+.08*np.eye(len(sd)),z.T@(E-E.mean())/len(z))
    size=np.sqrt(max(0,direction@S@direction))
    v=direction/sd
    v*=min(1.,.035/max(size,1e-14),.02/max(abs(v[:54]).max(),1e-14),.1/max(abs(v[54:]).max(),1e-14))
    return v
def train(tag,seed=1794000,init=881,suffix=''):
    t0=time.monotonic()
    ref=points()[::6]
    p=setup(tag,init)
    assert pressure(p,ref)<0
    data,rates=draw(p,seed,1.,24,1,4800,64)
    x=data[:,0,:52].reshape(24,26,2).copy()
    h=rates[:,2].copy()
    path=[vector(p)]
    history=[]
    for step in range(24):
        y,rates=advance(p,x,h,seed+100*(step+1),64,32,16)
        x=y[:,-1].copy()
        assert rates[:,0].min()>0
        e,o,g=batch(y.reshape(-1,26,2),p)
        assert np.isfinite(e).all() and np.isfinite(o).all()
        delta=update(e,o,step)
        assign(p,path[-1]+delta)
        score=pressure(p,ref)
        assert score<0,score
        history.append(dict(mean=e.mean()*1e6,sd=e.std()*1e6,rates=rates,pressure=score))
        path.append(vector(p))
        if step%4==3:print(tag,step+1,e.mean()*1e6,score,round(time.monotonic()-t0,2),flush=True)
    final=np.mean(path[-8:],axis=0)
    assert pressure(assign(p,final),ref)<0
    np.savez_compressed(folder/(tag+suffix+'.npz'),path=path,final=final,init=init,seed=seed)
    save(tag+suffix,history)
def load(tag,idx='final'):
    if tag=='ref':return initial('warm')
    d=np.load(folder/(tag+'.npz'))
    return assign(initial('warm'),d['final'] if idx=='final' else d['path'][idx])
if __name__=='__main__':
    for tag in sys.argv[1:]:train(tag)
