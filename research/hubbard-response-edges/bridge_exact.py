"""Exhaustively test the bridge and actual replay kernel on signed finite controls."""
import numpy as np
from direct_exact import test
from joint import kernel,cost
from bridge_stats import window,factor,weights
from bridge_draw import bridge

def check(L,n):
    H,C,P=test(L,n,np.ones(L))
    # P is the component-mixture proposal from direct_exact. Include every edge.
    V=(C*C).sum(1)
    density=V+C.sum(1)**2/3
    R=density/V
    prob=density/density.sum()
    K=P*np.minimum(1,R[None,:]/R[:,None])
    K+=np.diag(1-K.sum(1))
    d=prob[:,None]*K
    errors=[abs(d-d.T).max(),abs(prob@K-prob).max(),abs(K.sum(1)-1).max()]
    assert abs(prob@P-prob).max()>1e-5
    i,j=np.nonzero(H-np.diag(np.diag(H)))
    deg=np.bincount(i)
    # Nonconstant bare ratio. Energies per site. Exact signs include odd boundary terms.
    bare=np.random.default_rng(742+L).normal(size=C.shape)
    obs=np.stack([np.log(abs(C)),np.sign(C),(H@C)/C/L,bare/C],-1)
    p,r=bridge(obs)
    errors.extend([abs(r-R).max(),abs(p-C*C/V[:,None]).max()])
    x,y=obs[i,None],obs[j,None]
    rows=np.arange(len(i))[:,None]
    m=np.stack((deg[i],-H[i,j]),-1)[:,None]
    mass=prob[i]/deg[i]
    bad=0
    for shifts in [(0,),{0:1.,1:np.sqrt(2.),2:1.},tuple(range(L))]:
        A=window(C,shifts);B=window(bare,shifts)
        for mode in ['individual','mixture']:
            k=kernel(x,y,rows,m,L/6,shifts,mode)
            for tag in ['ratio','first','local']:
                if tag=='local':
                    f,g=[1-.06*np.tanh(e) for e in k[1:3]]
                    psi=A*(1-.06*np.tanh((H@A)/A/L))
                else:
                    f,g=[factor(o,shifts,first=(tag=='first')) for o in (x,y)]
                    def apply(a,b):
                        z=2*(a-b)
                        return a*(1+(.035*a+.010*z)*z/(a*a+z*z))
                    psi=apply(A,B) if tag=='ratio' else window(apply(C,bare),shifts)
                target=(psi*(H@psi)).sum()/(psi**2).sum()/L
                part=cost(k,f,g)[:,0,:]
                estimate=(mass*weights(x)[:,0,0])@part
                errors.append(abs(estimate[0]/estimate[1]-target))
                naive=mass@part
                bad=max(bad,abs(naive[0]/naive[1]-target))
    print('bridge',L,n,'states',len(C),'oriented edges',len(i),'max error',max(errors),
          'max error dropping density correction',bad)
    assert max(errors)<1.e-12 and bad>1.e-6
if __name__=='__main__':
    check(4,2)
    check(8,1)
