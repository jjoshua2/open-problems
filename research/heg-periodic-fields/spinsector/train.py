from magnon import *
from scipy.optimize import minimize
fnA=ct.CDLL('./spinsector/angle.so').angles
fnA.argtypes=[I,I,V,V,I,V,V,V];fnA.restype=None
def angles(x,cell,q,t):
    n=x.shape[-1]//2;nt=len(t)//4
    assert len(t)==nt*4 and 1<=nt<=8 and n<=128
    a=np.empty((len(x),n+2*n*n))
    cell,q,t,x=[np.ascontiguousarray(v,float) for v in [cell,q,t,x]]
    fnA(n,len(x),cell.ctypes.data,q.ctypes.data,nt,t.ctypes.data,x.ctypes.data,a.ctypes.data)
    return a[:,:n],a[:,n:].reshape(len(x),n,2*n)
def train():
    t=np.array(load('motionFM32')['t'][1:]);cell=8*fc.a
    q=2*np.pi*np.linalg.inv(cell.T)[1];v=np.ascontiguousarray(bank('raceFM32')[:8,::56,7:]).reshape(-1,128)
    def trace(t):
        _,g=angles(v,cell,q,t)
        return np.sum(g*g)/(len(v)*64*(q@q))
    history=[]
    for m in range(1,5):
        if m>1:t=np.r_[t,np.zeros(4)]
        r=minimize(trace,t,method='L-BFGS-B',bounds=[(-1.,1.)]*len(t),options={'maxiter':65,'ftol':1.e-8})
        t=r.x;print(m,r.fun,r.nfev,t,flush=True)
        h=.00001;y=v[0];a,g=angles(y[None],cell,q,t)
        w=angles(y+h*np.eye(128),cell,q,t)[0];z=angles(y-h*np.eye(128),cell,q,t)[0]
        errg=abs(g[0].T-(w-z)/(2*h)).max()
        assert errg<1.e-7
        history.append(dict(t=t,objective=r.fun,fd=errg,status=r.message))
        save('training',dict(history=history))
if __name__=='__main__':train()
