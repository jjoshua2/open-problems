"""Independent valence-bond resolution. Use products omitting one edge even at exact zeros."""
from double import *
from math import factorial
def covers(s):
    if not s:
        yield []
        return
    for j in range(1,len(s)):
        for h in covers(s[1:j]+s[j+1:]):yield [(s[0],s[j])]+h
def test(n):
    rng=np.random.default_rng(n+147);m=n//2
    u=np.arange(n)%2*np.pi
    theta=np.stack([u,rng.uniform(0,6,n),u+.2*rng.normal(size=n),np.arange(n)%3*(2*np.pi/3)])
    d=rng.normal(size=(len(theta),n,n*2));x=rng.normal(size=(len(theta),n*2))
    a,_=spin(x,np.ones(2),theta,d,True);W=T=0.
    for pairs in covers(list(range(n))):
        i,j=np.array(pairs).T;v=(theta[:,i]-theta[:,j])/2;z=np.sin(v)
        W+=np.prod(z,axis=1)**2
        g=sum(.5*(np.cos(v[:,k])*np.prod(np.delete(z,k,axis=1),axis=1))[:,None]*(d[:,l]-d[:,r]) for k,(l,r) in enumerate(pairs))
        T+=(g*g).sum(1)
    r=np.c_[W,T]/factorial(m+1)
    diff=abs(r-a[:,:2]).max(0);assert max(diff)<1.e-9 and abs(T[0])<1.e-18
    return dict(diff=diff,balanced=r[0],values=r)
if __name__=='__main__':
    z={n:test(n) for n in (4,6,8,10)};store('matching',z);print([v['diff'] for v in z.values()])
