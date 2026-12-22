"""Match boundary conditions, spatial parent and spin transport for long and staggered windings."""
from jointlock import *
import bccspin as b3
def probe(k):
    cube=k=='bcc54'
    if cube:
        n=54;cell=b3.L*np.eye(3);q=b3.q;r=90;t=readout('fitbcc')['history'][-1]
        Q=3*q
        def calc(x):
            a,g,u,D=b3.model(x,t['t']);return a+t['lam']*u,g+t['lam']*D
    elif k=='hexWCfm0':
        from three import L
        n=108;cell=L;r=32;t=np.array(readout('train1')['p'])
        Q=(np.array([1.,-1.])@np.linalg.inv(fc.a.T))*2*np.pi/3
        q=Q/3
        assert np.allclose(cell@q/(2*np.pi),[2,0])
    else:
        n,cell,q=geom(k);r=32;t=np.array(readout('train1')['p'])
        Q=np.pi*np.linalg.inv(fc.a.T)[0]

    d=len(q);K=5.e5/n/r**2
    # The 64-site M point leaves the twist fixed, while q swaps two symmetry-equivalent twists.
    delta=cell@(Q-q)/(2*np.pi)
    if n!=64:assert abs(delta-2*np.rint(delta/2)).max()<1.e-9,delta
    y=bank(k if cube or n==108 else 'race'+k)
    sel=(slice(8,None) if n==64 else slice(None),slice(None,None,10 if n==128 else 9))
    y=y[sel];x=y[:,:,7:].reshape(-1,n*d)
    w=np.load(cache/('weight'+k+'.npz'));A=w['a'][sel];B=w['b'][sel]
    E=A*y[:,:,4]+B;E0=leave(E)/leave(A)
    out={}
    for name,freq in [('long',q),('staggered',Q)]:
        vs=[]
        for i in range(0,len(x),8):
            xx=x[i:i+8]
            if cube:
                a,g=calc(xx);a*=freq[0]/q[0];g*=freq[0]/q[0]
            else:a,g=one(xx,cell,freq,t)
            c,rho=spin(xx,freq,a,g,True)
            other=spin(xx,q if name=='staggered' else Q,a,g,True)[0][:,2]
            tr=np.sum(g*g,(1,2))*K/4
            nem=abs(np.exp(2j*a).mean(1))**2
            vs.append(np.c_[c,other,(rho*rho).sum(1),tr,nem])
        W,T,H,R,J,F,raw,nem=np.concatenate(vs).reshape(*A.shape,8).transpose(2,0,1)
        assert W.min()>0 and abs(R/W).max()<1.e-7
        Z=leave(W*E+K*A*T)/leave(A*W)
        Hq,HQ=(H,J) if name=='long' else (J,H)
        s=dict(E=err(Z),cost=err(Z-E0),kinetic=err(K*leave(A*T)/leave(A*W)),normalizedCost=err(K*leave(A*(T/W-.25*F))/leave(A)),low=err(leave(A*Hq)/leave(A*W)),high=err(leave(A*HQ)/leave(A*W)),res=abs(R/W).max(),ess=(A*W).mean()**2/((A*W)**2).mean())
        s.update(unprojected=err(leave(A*raw)/leave(A)),secondHarmonic=err(leave(A*nem)/leave(A)),norm=err(leave(A*W)/leave(A)))
        if name=='long':base=Z;first=raw
        else:
            s['extra']=err(Z-base)
            scale=(Q@Q)/(q@q)
            s['quadraticResidual']=err((Z-E0)-scale*(base-E0))
            s['rawResidual']=err(leave(A*(raw-scale*first))/leave(A))
            if n in [54,108]:assert abs(raw-9*first).max()<1.e-8
        out[name]=s;print(k,name,s,flush=True)
    store('probe'+k,dict(q=q,Q=Q,delta=delta,m=len(x),stats=out))
if __name__=='__main__':
    for k in sys.argv[1:]:probe(k)
