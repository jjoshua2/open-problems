from fluid import *
import state54
def checkstate(r,stage):
    n=54;p=state54.weights(r,stage);x=np.load(cache/('fluid54_%d.npy'%r))[:12,7,7:].copy()
    T=call(p,n,r,x)
    def state(q):return state54.apply(np,q.reshape(n,3),p,r)
    a=np.array([state(q) for q in x])
    assert np.all(T[:,1]==a[:,0])
    err=np.max(abs(T[:,0]-a[:,1]))
    assert err<1e-8,(err,stage)
    z=x[0].reshape(n,3);M=z.copy();M[[2,4]]=M[[4,2]]
    b=np.array([state(M),state(np.roll(z,27,axis=0)),state(-z),state(z+.1)])
    np.testing.assert_allclose(b[:,1],a[0,1],atol=1e-9,rtol=0)
    assert b[0,0]==-a[0,0]
    def fd(h):
        dx=np.eye(n*3)*h
        A=np.array([[state(x[0]+u)[1],state(x[0]-u)[1]] for u in dx])
        return np.r_[(A[:,0]-A[:,1])/(2*h)-T[0,6:],(A-a[0,1]).sum()/h**2-T[0,2]]
    diff=(4*fd(.0004)-fd(.0008))/3
    assert max(abs(diff[:-1]))<1e-5 and abs(diff[-1])<.005
    ans=dict(log=err,grad=max(abs(diff[:-1])),lap=abs(diff[-1]),lapEnergy=5.e5*abs(diff[-1])/n/r**2)
    print(r,stage,ans,flush=True)
    return ans
if __name__=='__main__':
    a={f'{r}_{s}':checkstate(r,s) for r in [30,90] for s in ['amplitude','node','post','second']}
    (dest/'verify54.json').write_text(json.dumps(a,indent=1))
