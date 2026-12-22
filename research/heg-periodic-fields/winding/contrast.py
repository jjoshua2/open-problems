"""Does lattice locking improve a fluid? Compare same twist-averaged parent trials."""
from jointlock import *
def calc(k):
    n,L,q=geom(k);y=bank('race'+k)
    x=y[:,:,7:].reshape(-1,256)
    if 'WC' in k:
        w=np.load(cache/('weight'+k+'.npz'));A,B=w['a'],w['b']
        v0=np.load(cache/('frozen'+k+'.npz'))['val'].reshape(*A.shape,4)
    else:
        A=np.ones_like(y[:,:,5]);B=y[:,:,2]
        v0=np.load(cache/('deep'+k+'.npy'))
    E=A*y[:,:,4]+B;K=5.e5/n/32**2
    t=getlock()[:-5]
    def en(v):
        W,T,H,z=v.transpose(2,0,1);assert W.min()>0 and abs(z/W).max()<1.e-6
        return leave(W*E+A*K*T)/leave(A*W)
    ref=en(v0);base=leave(E)/leave(A)
    def batch(x):
        a,g=basis(x,L,q,t,(1,))
        b=spin(x,q,a[:,0]-a[:,1],g[:,0]-g[:,1])[0]
        j=g.reshape(len(x),2,-1)
        Q=(j@j.transpose(0,2,1))/(n*(q@q))
        return b,Q
    v,Q=map(np.concatenate,zip(*(batch(x[i:i+24]) for i in range(0,len(x),24))))
    v=v.reshape(*A.shape,4);z=en(v)
    M=Q.reshape(*A.shape,2,2)
    c=leave(A*M[:,:,0,1]);d=leave(A*M[:,:,1,1])
    ans=dict(local=err(ref-base),locked=err(z-base),saving=err(ref-z),traceOpt=err(-c/d),
        traceSaving=err((2*c-d)/leave(A)),spin=err(leave(A*v[:,:,2])/leave(A*v[:,:,0])))
    if 'WC' in k:
        for tag in ['locked','joint']:
            v=np.load(cache/(tag+k+'.npz'))['val'].reshape(*A.shape,4)
            ans[tag+'VsUnit']=err(z-en(v));ans[tag+'VsLocal']=err(ref-en(v))
    store('contrast'+k,ans);print(k,ans,flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:calc(k)
