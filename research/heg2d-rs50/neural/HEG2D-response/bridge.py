# SPDX-License-Identifier: Apache-2.0
"""Sample the geometric mean of the two target densities in preimage coordinates."""
from direct import propose,total,params,L
from generate import fields,features
from build_neural import expand,local
from response import spectral
from candidate import long
from report import np,save,gain,stats,evaluate,blocks,rhat
from pathlib import Path
import sys,time
def logratio(x):
    y=x.copy()
    F=features(y,L,50.)[0][:,[0,1,6,7]]
    ld=np.zeros(len(x))
    h=np.zeros((len(y),52))
    out=[]
    for step in range(1,17):
        g,H=fields(y,h,1.)[2:4]
        sg,d=np.linalg.slogdet(np.eye(52)+H/8)
        assert np.all(sg==1)
        ld+=d
        y+=g.reshape(x.shape)/8
        if step==8:out.append(2*F@spectral+ld)
        if step==16:out.append(4*F@long+ld)
    return np.mean(out,axis=0)
def draw():
    start=time.process_time()
    rng=np.random.default_rng(8174023)
    n,burn,count=24,180,240
    seeds=rng.permutation(n*(burn+count)).reshape(-1,n)+3391000
    par=params()
    x=rng.random((n,26,2))
    w=logratio(x)
    poses=[];weights=[];rates=[];refresh=[]
    for i in range(burn+count):
        if i%30==0:
            z=rng.random(x.shape)
            new=logratio(z)
            take=np.log(rng.random(n))<total(z,par,new)-total(x,par,w)
            refresh.append(take)
            x[take]=z[take]
            w[take]=new[take]
        y=propose(x,par,seeds[i])
        q=logratio(y)
        ok=np.log(rng.random(n))<q-w
        x[ok]=y[ok]
        w[ok]=q[ok]
        if i>=burn:
            rates.append(ok)
            if i%2==1:
                poses.append(x.copy())
                weights.append(w.copy())
        if i%100==99:print(i+1,time.process_time()-start,flush=True)
    x=np.stack(poses,axis=1)
    logs=np.stack(weights,axis=1)
    mode=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    y=x.reshape(-1,26,2)
    a=local(y,par,L)
    a[:,0]+=.5*a[:,2]+.25*a[:,3]
    a[:,5:57]+=.5*a[:,57:]
    a[:,1:5]=0.
    a[:,57:]=0.
    z=np.vstack([expand(y[i:i+32],50,L,a[i:i+32],False)[:,[1,3],:20] for i in range(0,len(y),32)])
    z=z.reshape(n,count//2,2,20)
    np.savez_compressed('archive/bridge.npz',z=z,logs=logs,mode=mode,probes=x[:,::30],
                        rates=np.mean(rates,axis=0),refresh=np.array(refresh))
    print('CPU seconds',time.process_time()-start,flush=True)

def measure(z,coef):
    K=np.empty((*z.shape[:2],4,4))
    i,j=np.triu_indices(4)
    K[:,:,i,j]=K[:,:,j,i]=z[:,:,10:]
    return evaluate((z[:,:,0],z[:,:,1],z[:,:,2:6],z[:,:,6:10],K),coef)

def analyze():
    r=np.load('archive/bridge.npz')
    z=r['z']
    y=dict(short=measure(z[:,:,0],spectral),long=measure(z[:,:,1],long),doubled=measure(z[:,:,1],spectral))
    np.testing.assert_allclose((y['short'][:,:,0]+y['long'][:,:,0])/2,r['logs'],rtol=0.,atol=1.e-8)
    for t in y.values():t[:,:,0]-=r['logs']
    out=dict(accept=r['rates'].mean(),refresh=r['refresh'].sum().item(),mode=r['mode'].mean(),
             mode_rhat=rhat(r['mode']),difference_rhat=rhat(stats(y['short'])[1]-stats(y['long'])[1]))
    for k,a in y.items():
        m=stats(a)
        out[k]=dict(energy=m[0],se=max(blocks(m[1]),(len(a)-1)*m[2].std(ddof=1)/np.sqrt(len(a))),
                    ess=m[3],chain=m[5],rhat=rhat(m[1]))
    for name,sl in [('all',np.s_[:,:]),('even',np.s_[::2]),('odd',np.s_[1::2]),('first',np.s_[:,:60]),('last',np.s_[:,60:])]:
        a,b,c=[stats(y[k][sl]) for k in ['short','long','doubled']]
        out[name]=dict(primary=gain(b,a),length=gain(c,a),coefficients=gain(b,c),loo=[(a[2]-b[2]).min(),(a[2]-b[2]).max()])
    print(out)
    return out
if __name__=='__main__':
    if '--generate' in sys.argv:draw()
    save('bridge.json',analyze())
