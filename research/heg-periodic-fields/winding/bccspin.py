"""Spin zero, Gamma, on a fully polarized BCC parent. Train on the separate AF bank."""
from double import *
from scipy.optimize import minimize
from itertools import product
n=54;L=(4*np.pi*n/3)**(1/3)
q=np.array([2*np.pi/L,0.,0.]);G=np.array([p for p in product(range(-1,2),repeat=3) if p>(0,0,0) and np.dot(p,p)==2])*3*q[0]
assert len(G)==6 and L>6.08
ang=ct.CDLL('./winding/cubic.so').angle3
ang.argtypes=[ct.c_int,ct.c_double,ct.c_void_p,ct.c_int]+[ct.c_void_p]*3;ang.restype=None
def flow(x,t,v):
    x,t,v=[np.ascontiguousarray(a,float) for a in (x,t,v)]
    assert x.shape[1]==162 and len(t)%4==0 and 0<len(t)<=32
    a=np.empty((len(x),n*163))
    ang(len(x),L,v.ctypes.data,len(t)//4,t.ctypes.data,x.ctypes.data,a.ctypes.data)
    return a[:,:n].copy(),a[:,n:].reshape(len(x),n,162).copy()
def model(x,t):
    A,J=map(np.stack,zip(*(flow(x,t,v) for v in np.eye(3))))
    def apply(v):return np.tensordot(v,A,1),np.tensordot(v,J,1)
    a,g=apply(q);u=np.zeros_like(a);D=np.zeros_like(g)
    for k in G:
        h,dy=apply(k)
        w=(k@q)/(n*(k@k));c=np.cos(h);s=np.sin(h)
        C=c.sum(1)[:,None];S=s.sum(1)[:,None]
        u+=w*(s*C-c*S)
        D+=w*(c*C+s*S)[:,:,None]*dy
        for b in [s,c]:D-=w*b[:,:,None]*np.einsum('ij,ijd->id',b,dy)[:,None]
    return a,g,u,D
def fit():
    x=bank('fX90')[:8,::128,7:].reshape(-1,162)
    def trace(t):
        g=flow(x,t,q)[1];return np.sum(g*g)/(len(x)*n*(q@q))
    hist=[];t=[]
    for m in range(1,5):
        r=minimize(trace,np.r_[t,np.zeros(4)],method='L-BFGS-B',bounds=[(-1,1)]*4*m,options={'maxiter':32,'ftol':1.e-8})
        t=r.x
        a,g,u,D=model(x,t);b=-np.sum(g*D)/np.sum(D*D)
        z=dict(t=t,lam=b,trace=trace(t),locked=np.sum((g+b*D)**2)/(len(x)*n*(q@q)))
        print(m,z,flush=True);hist.append(z)
    store('fitbcc',dict(history=hist))
def run():
    z=readout('fitbcc')['history'][-1];t=np.array(z['t']);l=z['lam']
    y=bank('bcc54');x=y[:,:,7:].reshape(-1,162);v=x[0]
    def test(x):
        a,g,b,d=model(x,t);return a+l*b,g+l*d
    a,g=test(v[None]);h=1.e-5*np.eye(162)
    u,w=np.split(test(np.r_[v+h,v-h])[0],2)
    fd=abs((u-w)/2.e-5-g[0].T).max()
    d=v.copy();d[0]+=L
    e=test(d[None])[0]-a;e[0,0]-=2*np.pi
    c=v+np.tile([.3,.2,-.1],n)
    shift=abs(test(c[None])[0]-a-q[0]*.3).max()
    assert max(fd,abs(e).max(),shift)<1.e-6
    dat=np.load(cache/'weightbcc54.npz');A,B=dat['a'],dat['b']
    E=A*y[:,:,4]+B;E0=leave(E)/leave(A);K=5.e5/n/90**2
    assert abs(E0[0]-readout('movebcc54')['energy'][0])<1.e-6
    vals=[[],[],[]]
    for i in range(0,len(x),32):
        xx=x[i:i+32];a,g,u,D=model(xx,t)
        for j,(aa,gg) in enumerate([(xx.reshape(-1,n,3)@q,np.broadcast_to(np.kron(np.eye(n),q),g.shape)),(a,g),(a+l*u,g+l*D)]):
            c,r=spin(xx,q,aa,gg,True)
            vals[j].append(np.c_[c,(r*r).sum(1)])
    stats={};base=None
    for key,vs in zip(['raw','local','locked'],vals):
        W,T,H,R,F=np.concatenate(vs).reshape(*A.shape,5).transpose(2,0,1)
        assert W.min()>0 and abs(R/W).max()<1.e-7
        Z=leave(W*E+K*A*T)/leave(A*W)
        if key=='local':base=Z
        s=dict(E=err(Z),cost=err(Z-E0),normalizedCost=err(K*leave(A*(T/W-.25*F))/leave(A)),spin=err(leave(A*H)/leave(A*W)),res=abs(R/W).max(),ess=(A*W).mean()**2/((A*W)**2).mean(),pinned=err(leave(W*y[:,:,5]+K*T)/leave(W)-leave(y[:,:,5])))
        if key=='locked':s['saving']=err(base-Z)
        stats[key]=s;print(key,s,flush=True)
    store('bccspin',dict(q=q,fd=fd,shift=shift,wrap=abs(e).max(),stats=stats))
if __name__=='__main__':
    if 'score' not in sys.argv:fit()
    run()
