"""Geometric test only. The chords are not a sample of the surface measure."""
from screen import *
import state3
def scan():
    g,v,c,x,*_=bank('14_30-2')
    v=np.r_[v,np.zeros(4)]
    w=v.copy();w[23:]=np.load('order/tc14_30.npz')['quad']
    # Random one-particle chords, with start samples from the earlier round-two walk.
    X=x[:,::16].reshape(-1,42).copy()
    rng=np.random.default_rng(841)
    d=np.zeros((len(X),14,3))
    d[np.arange(len(X)),rng.integers(14,size=len(X))]=rng.uniform(-.5,.5,(len(X),3))*g.L
    d=d.reshape(len(X),-1)
    def signs(x):return detq(g,x,[v,w])[:,:,1]
    a=signs(X);b=signs(X+d)
    idx=np.flatnonzero((a[:,0]==a[:,1])&(b[:,0]==b[:,1])&(a[:,0]!=b[:,0]))[:128]
    assert len(idx)==128
    X=X[idx];d=d[idx];a=a[idx,0]
    def root(u):
        l=np.zeros(len(X));r=l+1
        for i in range(32):
            t=(l+r)/2
            same=detq(g,X+t[:,None]*d,u)[:,0,1]==a
            l=np.where(same,t,l);r=np.where(same,r,t)
        return (l+r)/2
    t,r=root(v),root(w)
    middle=X+((t+r)/2)[:,None]*d
    s=signs(middle)
    good=s[:,0]!=s[:,1]
    # Compare signs up to a constant convention at the endpoints.
    q=dict(np.load('order/tc14_30.npz'))
    fn=state3.make(instance(g))
    old=dict(q,quad=q['quad']*0)
    for params,j in [(old,0),(q,1)]:
        sign=np.array([fn(params,g.r*h)[0] for h in middle])
        assert np.all(sign*s[:,j]==sign[0]*s[0,j])
    ans=dict(chords=len(X),opposite_midpoints=int(good.sum()),median=float(np.median(abs(t-r)*np.linalg.norm(d,axis=1))),shortest=float(np.min(abs(t-r)*np.linalg.norm(d,axis=1))))
    print(ans)
    (dest/'chord.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':scan()
