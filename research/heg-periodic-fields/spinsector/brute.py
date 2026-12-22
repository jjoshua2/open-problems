"""Independent eight-spin Casimir and spin structure factor control for all four steps."""
from itertools import combinations
from deep import *
n=8;cell=np.eye(2)*13;q=np.array([.43,.26])
x=np.random.default_rng(9426).normal(size=(8,2))*1.43
t=np.array(load('training')['history'][-1]['t'])
a=np.eye(n)[np.array(list(combinations(range(n),4)))].sum(1)
b=np.eye(n)[np.array(list(combinations(range(n),3)))].sum(1)
R=(b@a.T==3).astype(float)
P=np.eye(len(a))-R.T@np.linalg.solve(R@R.T,R)
def state(x):
    y=x.copy()
    for p in t.reshape(-1,4):
        d=y[:,None]-y[None,:];d-=np.rint(d@np.linalg.inv(cell))@cell
        h=np.maximum(0,1-(d*d).sum(2)[:,:,None]/np.array([2.15,3.04,4.1,5.5])**2)**3
        y+=(d*(h@p)[:,:,None]).sum(1)
    theta=y@q/2
    return P@np.prod(np.where(a>0,np.cos(theta),np.sin(theta)),1)
u=state(x);T=sum(np.linalg.norm(state(x+h)-state(x-h))**2/(.00002**2) for h in np.eye(2*n).reshape(-1,n,2)*.00001)
v=np.array([u@u,T,(u*u)@(abs((2*a-1)@np.exp(1j*x@q))**2)/n**2,0])
r=dense(x.reshape(1,-1),cell,q,t,True)[0]
assert np.max(abs(r-v))<1.e-8 and np.max(abs(R@u))<1.e-12
out=dict(dim=len(a),rank=np.linalg.matrix_rank(P),raiseError=np.max(abs(R@u)),explicit=v,quadrature=r,diff=abs(r-v))
print(out);save('brute',out)
