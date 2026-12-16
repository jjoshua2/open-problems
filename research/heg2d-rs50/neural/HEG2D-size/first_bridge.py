# SPDX-License-Identifier: Apache-2.0
"""Common mixture over all tested determinants, including a disjoint late window."""
from first_train import *
tags=['ref','warm','prior','add','plasma','plus']
def at(tag,r,idx='final'):
    from arc_density import coefficients
    u,c,p,w,bb,a,bc,k=load(tag,idx)
    scale=np.sqrt(r/50.)
    ur=coefficients(r/50)[0]
    return ur,c,p*scale,w,bb,a*scale,bc,k*scale
def pack(states):
    ref=states[0]
    offsets=np.array([np.median(logs(points()[::6],s)-logs(points()[::6],ref)) for s in states])
    return (ref[0],ref[1],ref[2],ref[-1],*[np.stack([s[i] for s in states]) for i in range(2,7)],offsets)
@njit(cache=True)
def mixture(x,m):
    u,c,p,k,P,W,B,A,BC,off=m
    y,J=nb.original_terms(x,u,c,p)
    z=.5*k*((y-x)**2).sum(axis=1)
    b=np.maximum(z-4.,0.)
    J+=np.sum(z-b+b/np.sqrt(1+(b/4)**2))
    q=nn.descriptors(x)
    v,h=bf.features_from_q(x,q)
    shells=np.zeros(8)
    for i in range(len(nb.G)):
        t=x@nb.G[i]
        shells[nb.SH[i]]+=np.sin(t).sum()**2+np.cos(t).sum()**2-26
    val=-np.inf
    for j in range(len(P)):
        a=nb.slater(y+bf.displacement(v,h,BC[j]),J)[1]
        a+=np.sum(np.tanh(q@W[j]+B[j])@A[j])
        a+=shells@(P[j,:8]-p[:8])-off[j]
        val=np.logaddexp(val,2*a)
    return val
@njit(cache=True,parallel=True)
def bridge(m,seed,windows):
    data=np.empty((windows,24,80,53))
    rates=np.zeros((windows,24,3))
    for i in prange(24):
        np.random.seed(seed+i)
        x=np.random.random((26,2))
        if i%2:x=.5+.14*(x-.5)
        a=mixture(x,m)
        h=.009
        ok=0
        for t in range(4800+9600*(windows-1)+5120):
            win=max(0,(t-4800)//9600)
            tick=t-4800-win*9600
            z=(x+np.random.normal(0.,h,(26,2)))%1.
            l=mixture(z,m)
            if np.log(np.random.random())<l-a:
                x,a=z,l
                if t<4800:ok+=1
                elif tick<5120:rates[win,i,0]+=1
            if t%4==3:
                j,k=np.random.randint(13),13+np.random.randint(13)
                z=x.copy()
                z[j]=x[k]
                z[k]=x[j]
                l=mixture(z,m)
                if np.log(np.random.random())<l-a:
                    x,a=z,l
                    if 0<=tick<5120:rates[win,i,1]+=1
            if t<4800 and t%100==99:
                h*=np.exp(.5*(ok/100-.4))
                ok=0
            if 0<=tick<5120 and tick%64==63:
                data[win,i,tick//64,:52]=x.ravel()
                data[win,i,tick//64,52]=a
                rates[win,i,2]=h
    return data,rates/np.array([5120.,1280.,1.])
def generate(r,seed,windows):
    m=pack([at(k,r) for k in tags])
    a,rates=bridge(m,seed,windows)
    assert np.isfinite(a).all() and rates[:,:,0].min()>0
    for i,key in enumerate(['early','late'] if windows==2 else ['transfer']):
        np.savez_compressed(folder/(key+'.npz'),x=a[i],rates=rates[i],r=r,seed=seed,offset=m[-1])
        print(key,rates[i].mean(0),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='compile':bridge(pack([initial('warm')]),1,0)
    else:
        generate(50,1801100,2)
        generate(46,1801200,1)
