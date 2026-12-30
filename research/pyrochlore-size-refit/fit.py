"""Freeze projected Ritz fits using training only, including all-edge variance."""
import json
import numpy as np
from sample import load

def solve(x,y,ref,cols,ridge=0.,beta=0.,steps=None,recycle=True):
    # First coordinate the normalized anchor. All other columns projected off it.
    norm=len(x)**.5
    eye=np.eye(x.shape[1])
    a=ref*norm/np.linalg.norm(x@ref)
    T=eye[:,list(cols)]
    T-=np.outer(a,((x@a)@(x@T))/len(x))
    T/=np.maximum(np.linalg.norm(x@T,axis=0)/norm,1e-9)
    z=x@T
    d,Q=np.linalg.eigh(z.T@z/len(z))
    keep=d>.002*d[-1]
    T=np.column_stack([a,T@(Q[:,keep]/np.sqrt(d[keep]))])
    z,b=x@T,y@T
    np.testing.assert_allclose(z.T@z/len(z),np.eye(z.shape[1]),atol=1e-7)
    h=z.T@b/len(z)
    h[0,:]=h[:,0]  # evaluate anchor cross terms using its Hamiltonian image
    h=(h+h.T)*.5
    R=b-h[0,0]*z
    A=h+beta*(R.T@R)/len(z)
    A[1:,1:]+=ridge*np.eye(len(A)-1)
    v=np.eye(len(A))[0]
    trace=[]
    old=None
    for it in range(steps or 1):
        if steps is None:
            v=np.linalg.eigh(A)[1][:,0]
        else:
            g=A@v-v*(v@A@v)
            if np.linalg.norm(g)<1.e-11: break
            g/=np.linalg.norm(g)
            sub=[v,g]
            if recycle and old is not None:
                p=old-v*(v@old)-g*(g@old)
                if np.linalg.norm(p)>1.e-9:sub.append(p/np.linalg.norm(p))
            B=np.linalg.qr(np.array(sub).T)[0]
            old,v=v,B@np.linalg.eigh(B.T@A@B)[1][:,0]
        v*=np.sign(v[0])
        trace.append([v@A@v,v@h@v,np.linalg.norm(A@v-v*(v@A@v))])
    assert v[0]>.7
    return T@v/v[0],dict(rank=len(v),trace=trace,ridge=ridge,beta=beta)

def fit(n):
    data=np.load('train%d.npz'%n)
    z=load(n)[0]
    xy=data['xy'].reshape(-1,52)
    x,y=xy[:,:25],xy[:,25:50]
    parent=np.eye(25)[0]
    linked=np.zeros(25)
    linked[1:4]=[1,-z['t'],z['s']]
    if n==96:
        linked[2]*=1.02
        linked[3]*=1.02**2
    co={'parent':parent,'linked':linked}
    sol={}
    def add(k,a,cols,**kw):
        co[k],sol[k]=solve(x,y,a,cols,**kw)
    add('global',linked,range(1,4))
    G=co['global']
    for key,steps,history in [('first',1,True),('reset',2,False),('retain',2,True),('full',None,True)]:
        add(key,G,range(1,16),steps=steps,recycle=history,ridge=.1)
    co['half']=(G+co['retain'])/2
    # Test variance only as a training objective. Test energies are unchanged.
    add('variance',G,range(1,16),steps=2,ridge=.1,beta=.1)
    add('extended',G,range(1,25),steps=3,ridge=.2)
    add('extvar',G,range(1,25),steps=3,ridge=.2,beta=.1)
    # A better anchored fit can keep a bounded component as well.
    add('anchored',parent,range(1,25),steps=3,ridge=.2)
    assert np.allclose(sol['reset']['trace'][0],sol['retain']['trace'][0])
    out=dict(train=json.loads(str(data['meta'])),coefficients={k:a.tolist() for k,a in co.items()},fits=sol)
    for k,a in co.items():
        X,Y=x@a,y@a
        E=X@Y/(X@X)
        print(n,k,round(E/n,8),round(np.linalg.norm(Y-X*E)**2/(n*(X@X)),6))
    print(n,'t, s',-G[2]/G[1],G[3]/G[1])
    json.dump(out,open(f'fit{n}.json','x'),indent=1)
if __name__=='__main__':
    import sys
    for n in map(int,sys.argv[1:]):fit(n)
