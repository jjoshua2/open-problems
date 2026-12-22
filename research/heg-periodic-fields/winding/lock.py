"""Translation-invariant lattice corrections to spin winding. All angles are lifted, without rounding sites."""
from double import *
def basis(x,cell,q,t,orders=(1,3,4,7)):
    m,d=x.shape;n=d//2
    A,J=zip(*(angles(x,cell,v,t) for v in np.eye(2)))
    Y=np.stack(A,2)
    def apply(p):
        return Y@p,p[0]*J[0]+p[1]*J[1]
    a,g=apply(q)
    out=[a];grad=[g]
    U=np.array([(i,j) for i in range(5) for j in range(-4,5) if (i,j)>(0,0)])
    B=2*np.pi*np.linalg.inv(fc.a.T)
    for l in orders:
        i,j=U.T;z=U[(i*i+j*j-i*j)==l]@B
        assert len(z)>0 and abs(np.sin(.5*cell@z.T)).max()<1.e-9
        v=np.zeros_like(a);D=np.zeros_like(g)
        for k in z:
            h,dy=apply(k)
            # derivative of sum_j sin(k.(y_i-y_j))
            w=(k@q)/(n*(k@k));c=np.cos(h);s=np.sin(h)
            C=c.sum(1)[:,None];S=s.sum(1)[:,None]
            v+=w*(s*C-c*S)
            D+=w*(c*C+s*S)[:,:,None]*dy
            for b in [s,c]:D-=w*b[:,:,None]*np.einsum('ij,ijd->id',b,dy)[:,None]
        out.append(v);grad.append(D)
    return np.stack(out,1),np.stack(grad,1)
def fit():
    t=np.array(load('training')['history'][-1]['t']);n,cell,q=geom('WCfm32')
    y=bank('raceWCfm32');x=y[:8,::28,7:].reshape(-1,n*2)
    history=[]
    for label in ['local','raw']:
        u=t if label=='local' else np.zeros(4)
        Q=np.zeros((5,5))
        for i in range(0,len(x),16):
            a,J=basis(x[i:i+16],cell,q,u);b=J.reshape(len(a),5,-1)
            Q+=(b@b.transpose(0,2,1)).sum(0)
        Q/=len(x)*n*(q@q)
        for k in (1,2,4):
            v=np.r_[1.,-np.linalg.solve(Q[1:k+1,1:k+1],Q[1:k+1,0]),np.zeros(4-k)]
            history.append(dict(t=u,v=v,base=Q[0,0],objective=v@Q@v))
            print(label,k,Q[0,0],v@Q@v,v,flush=True)
    store('lock',dict(steps=history))
def model(x,cell,q,t):
    a,J=basis(x,cell,q,t[:-5])
    return np.einsum('i,nij->nj',t[-5:],a),np.einsum('i,nijk->njk',t[-5:],J)
def getlock():
    z=readout('lock')['steps'][2]
    return np.r_[z['t'],z['v']]
def check(t):
    x=bank('raceWCfm32')[9,0,7:];n,cell,q=geom('WCfm32')
    a,J=model(x[None],cell,q,t)
    r=2.e-5*np.eye(n*2)
    v,w=np.split(model(np.r_[x+r,x-r],cell,q,t)[0],2)
    err=abs((v-w)/4.e-5-J[0].T).max()
    u=x.reshape(n,2).copy();u[0]+=cell[1]
    d=model(u.reshape(1,-1),cell,q,t)[0]-a
    d[0,0]-=2*np.pi
    assert err<1.e-6 and abs(d).max()<1.e-8,(err,abs(d).max())
    store('lockcheck',dict(fd=err,wrap=abs(d).max()))
if __name__=='__main__':
    if not sys.argv[1:]:fit();check(getlock())
    for k in sys.argv[1:]:run(k,getlock(),'locked',model)
