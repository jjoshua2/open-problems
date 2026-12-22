"""Ritz within a fixed one-spin-deviation sector. Fit 64 only, then freeze."""
from magnon import *
from scipy.linalg import eigh
mat=ct.CDLL('./spinsector/spinwave.so').mat
mat.argtypes=[I,I,V,V,V,V];mat.restype=None
def solve(key,t=None):
    rec=load('magnon')[key];n=rec['n'];q=np.array(rec['q']);K=5e5/n/32**2
    l=np.array({64:8*fc.a,128:fc.L,108:L}[n]);assert np.min(1/np.linalg.norm(np.linalg.inv(l),axis=0))>11.
    y=bank(key if n==108 else 'race'+key)
    x=np.ascontiguousarray(y[:,:,7:]);e=y[:,:,5]
    Q=np.empty((*e.shape,2,5,5));mat(n,e.size,l.ctypes.data,q.ctypes.data,x.ctypes.data,Q.ctypes.data)
    S=Q[:,:,0];G=Q[:,:,1]
    def basis(xx):
        u=xx[:,None,:]-xx[None,:,:];u=u-np.rint(u@np.linalg.inv(l))@l
        w=(u@q)[:,:,None]*np.maximum(0,1-(u*u).sum(2)[:,:,None]/np.array([2.15,3.04,4.1,5.5])**2)**3
        b=np.exp(1j*(xx@q))[:,None]*np.c_[np.ones(n),1j*w.sum(1)]
        return b-b.mean(0)
    a=x[0,0].reshape(n,2);b=basis(a);u=np.arange(n)
    def grad(eps):
        return np.array([(basis(a+h)-basis(a-h))/(2*eps) for h in np.eye(n*2).reshape(-1,n,2)*eps]).reshape(-1,5)
    g=grad(.000012)
    diff=max(abs(S[0,0]-(b.conj().T@b).real).max(),abs(G[0,0]-(g.conj().T@g).real).max())
    assert diff<2e-6,diff
    start=0
    if t is None:
        start=len(e)//2;E=e[:start];A=S[:start].mean((0,1))
        B=(K*G[:start]+(E-E.mean())[:,:,None,None]*S[:start]).mean((0,1))
        v=eigh(B,A)[1][:,0];t=v/v[0]
    S,G,e=S[start:],G[start:],e[start:]
    def cost(v):
        w=(S@v)@v;k=(G@v)@v
        return leave(e*w+K*k)/leave(w)-leave(e)
    a=cost(np.eye(5)[0]);c=cost(t)
    ret=dict(t=t,train=start,fd=diff,cost=err(c),original=err(a),gain=err(a-c),E=err(leave(e)+c))
    print(key,ret,flush=True);save('motion'+key,ret)
    return t
if __name__=='__main__':
    t=solve('FM32')
    for key in ['LFM0','LFM1','hexFM0']:solve(key,t)
