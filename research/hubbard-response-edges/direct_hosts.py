"""Compare with stateful hosts in singleton, batch and connected-list modes."""
import numpy as np
from check_two import build,parse,connected
from direct_stats import combine
from sampler import State,load
from direct_draw import weights

def test(ly):
    # Separate archive, fixed evenly spaced parents, with the same particle counts.
    seed={16:1619,32:1613}[ly]
    with np.load(f'{ly}_{seed}_fresh.npz') as z:
        X=z['X'][::2,np.arange(0,16)%20] # Cartesian selection of 256 rows
    X=X.reshape(-1,6*ly)
    d=load(ly)
    w=weights(ly)
    st=State(d)
    o=np.stack([st.shift(X,b,False) for b in range(len(w))],1)
    l,s,_=combine(o,w)
    ref=l+1j*np.where(s<0,np.pi,0.)
    np.savez(f'refs{ly}',x=parse(X),logpsi=ref)
    parents=X[::16]
    # Evaluate actual energy on these parents without consulting archived energies.
    u=np.stack([st.shift(parents,b,True) for b in range(len(w))],1)
    _,_,e=combine(u,w)
    for name in (('16',) if ly==16 else ('32','three32')):
        h=build(name)
        target=ref if name!='32' else o[:,0,0]+1j*np.where(o[:,0,1]<0,np.pi,0.)
        energy=e if name!='32' else u[:,0,2]
        batch=np.concatenate([h(parse(t)) for t in np.split(X,32)])
        single=np.concatenate([h(parse(x[None])) for x in X])
        err=max(abs(single-target).max(),abs(batch-target).max())
        assert err<1.e-7
        errors=[];n=0
        for x,E in zip(parents,energy):
            y,H=connected(x,d)
            a=h(parse(y))
            errors.append(abs(H@np.exp(a-a[0])/len(x)-E))
            n+=len(y)
        print(name,'parents',len(X),'max complex log error',float(err),'max singleton vs batch',
              float(abs(single-batch).max()),'connected parents',len(parents),'rows',n,
              'max energy error',float(max(errors)),flush=True)
        assert max(errors)<1.e-8

if __name__=='__main__':
    for ly in (16,32):test(ly)
