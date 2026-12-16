# SPDX-License-Identifier: Apache-2.0
"""Independent Metropolis chains targeting the full capped + spectral state in preimage coordinates."""
from sample26 import np,njit,prange,params,wave,L,time
from energy26 import batch
from extrapolate import gradients
from generate import chunk,features,fields
from report import unpack,evaluate,blocks,rhat,save
from law import simple
import sys

@njit(cache=True,parallel=True)
def propose(x,par,seeds):
    # Each microstep is the same mixture of reversible kernels for the capped trial.
    out=x.copy()
    for i in prange(len(x)):
        np.random.seed(seeds[i])
        y=x[i].copy()
        l=wave(y,par,1.,4.)[1]
        for _ in range(16):
            if np.random.random()<.2:
                a=np.random.randint(13)
                b=13+np.random.randint(13)
                z=y.copy()
                z[a]=y[b]
                z[b]=y[a]
            else:
                z=(y+np.random.normal(0.,.008,(26,2)))%1.
            ll=wave(z,par,1.,4.)[1]
            if np.log(np.random.random())<2*(ll-l):
                y=z
                l=ll
        out[i]=y
    return out

def correction(x):
    y=x.copy()
    F=features(y,L,50.)[0]
    w=2*F@simple
    h=np.zeros((len(y),52))
    for _ in range(8):
        g,H=fields(y,h,1.)[2:4]
        sg,ld=np.linalg.slogdet(np.eye(52)+H/8)
        assert np.all(sg==1.)
        w+=ld
        y+=g.reshape(x.shape)/8
    return w

def total(x,par,w):
    return w+2*np.array([wave(y,par,1.,4.)[1] for y in x])

def generate(refresh):
    start=time.process_time()
    rng=np.random.default_rng(537815 if refresh else 537814)
    n,burn,count=24,200,200
    x=rng.random((n,26,2))
    x[1::2]=.5+.14*(x[1::2]-.5)
    par=params()
    w=correction(x)
    poses=[];weights=[];rates=[]
    seeds=rng.permutation(n*(count+burn)).reshape(-1,n)+(2800000 if refresh else 2600000)
    refreshes=[]
    for i in range(burn+count):
        # Uniform independent proposals on the entire box. Include the full
        # squared amplitude and Jacobian in this acceptance test.
        if refresh and i%25==0:
            z=rng.random(x.shape)
            new=correction(z)
            take=np.log(rng.random(n))<total(z,par,new)-total(x,par,w)
            refreshes.append(take)
            x[take]=z[take]
            w[take]=new[take]
        y=propose(x,par,seeds[i])
        q=correction(y)
        ok=np.log(rng.random(n))<(q-w)
        x[ok]=y[ok]
        w[ok]=q[ok]
        if i>=burn:
            rates.append(ok)
            if i%2==1:
                poses.append(x.copy())
                weights.append(w.copy())
        if i%100==99:print(i+1,w.min(),w.max(),time.process_time()-start,flush=True)
    x=np.stack(poses,axis=1)
    q=np.stack(weights,axis=1)
    mode=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    raw=x.reshape(n,count//2,52)
    e,f=batch(raw,par,np.array([4.]))
    base=(e+f[:,:,0,1:].sum(-1)).ravel()
    y=x.reshape(-1,26,2)
    u=gradients(y,par)
    z=np.vstack([chunk(26,50.,L,1.,y[i:i+24],u[i:i+24],u[i:i+24],base[i:i+24],np.zeros(24),i==0)
                 for i in range(0,len(y),24)]).reshape(n,count//2,2,54)
    obs=evaluate(unpack(z[:,:,1]),simple)
    np.testing.assert_allclose(obs[:,:,0],q,atol=1.e-8,rtol=0.)
    np.savez_compressed('direct.npz' if refresh else 'blocked.npz',refresh=np.array(refreshes),energy=obs[:,:,1],logratio=q,probes=raw[:,::25],
                        mode=mode,rates=np.mean(rates,axis=0))
    print('CPU seconds',time.process_time()-start,flush=True)
def analyze(label):
    d=np.load(label+'.npz')
    out={}
    for name,sl in [('all',slice(None)),('spread',slice(0,None,2)),('compressed',slice(1,None,2))]:
        e=d['energy'][sl]
        v=out[name]=dict(energy=e.mean(),se=blocks(e),accept=d['rates'][sl].mean(),
                         rhat=rhat(e),mode=d['mode'][sl].mean(),halves=e.reshape(len(e),2,-1).mean((0,2)).tolist())
        print(name,v)
    return out
if __name__=='__main__':
    label='blocked' if '--blocked' in sys.argv else 'direct'
    if '--generate' in sys.argv:generate(label=='direct')
    save(label+'.json',analyze(label))
