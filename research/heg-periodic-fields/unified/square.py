"""Exploratory 3D-to-2D spin projection on the old Muse joint correction."""
from projection import *
from shells import sl
def spin(g,x):
    x=np.ascontiguousarray(x).reshape(-1,2*g.n)
    def sh(q):
        q=np.ascontiguousarray(q)
        z=np.zeros((len(x),8,q.shape[1]+1))
        sl.shells(q.shape[1]//2,g.L,len(x),q.ctypes.data,z.ctypes.data)
        return z
    u=sh(x[:,:g.n]);d=sh(x[:,g.n:])
    # |up-down|^2 = 2(|up|^2+|down|^2) - |up+down|^2.
    return 2*np.concatenate([u[:,:,:1]+d[:,:,:1],u[:,:,1:],d[:,:,1:]],2)-sh(x)
def study2(item):
    g,c,o,s=init(item)
    y=np.load(cache/f'wave{item}.npy')
    e=np.load(cache/f'truth{item}.npz')['local']
    F=[];Q=[]
    for t in chunks(y[:,:,7:],128):
        z=features2(g,t)
        h=contract(z,c,1.5)
        z=np.concatenate([z,spin(g,t),h[:,None]],1)
        F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    f=np.vstack(F);q=np.vstack(Q)
    m=len(y)//2;L=m*e.shape[1];A=q[:L].mean(0)
    mu=f[:L].mean(0)
    grad=(f[:L]-mu).T@(e[:m].ravel()-e[:m].mean())/L
    ix=np.eye(49)[48]
    def project2(ids,base):
        j=np.array(ids)
        d=ix if base else 0*ix
        q0=(A+.001*np.diag(A.diagonal()))[np.ix_(j,j)]
        v=np.zeros(49)
        v[j]=np.linalg.solve(q0,(A@d-grad)[j])
        return v
    arms=[];models={}
    for key,ids,base in [('spin',range(40,48),False),('raw',range(40),True),('joint',range(48),True),('shell',range(32,48),False)]:
        v=project2(ids,base)
        models[key]=np.r_[v,-mu@v].tolist()
        t=(f[L:]-mu)@v
        z,p=limit(t,6 if base else 1.5)
        T=p[:,None]*v
        if base:
            T-=ix;z-=f[L:]@ix
        cost=np.einsum('ij,ijk,ik->i',T,q[L:],T)
        arms.append(np.stack([z,cost],1).reshape(m,-1,2))
    a=y[m:].copy();a[:,:,5]=e[m:]
    r=stats(g,a,np.stack([np.zeros_like(arms[0]),arms[1],arms[0],arms[2],arms[3]],2),['current','raw','spin','joint','shell'])
    r['models']=models
    print(item,r['by_trial']['joint']['raw'],[(k,h['current']['gain'],h['current']['se']) for k,h in r['by_trial'].items()],r['weights_ess'],flush=True)
    record(f'square{item}',r)
if __name__=='__main__':
    for item in sys.argv[1:]:study2(item)
