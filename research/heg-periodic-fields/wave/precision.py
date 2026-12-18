"""Actual residual local energy and two independent kinetic checks."""
from newwalk import *
g,c,o,s=init('14_90')
p=Fast(g,c,o,s).c
v=np.array(json.load(open(out/'residual_14_90.json'))['linearize'])
tr.cubic.argtypes=[R,P,P,P,I,P,P]
tr.cubic.restype=None
def calc(x):
    x=np.ascontiguousarray(x).reshape(-1,42)
    y=np.zeros((len(x),44))
    tr.cubic(2*np.pi/g.L,p.ctypes.data,s.ctypes.data,v.ctypes.data,len(x),x.ctypes.data,y.ctypes.data)
    return y
x=np.load(cache/'rw471000.npy')
z=x[:8,0]
def f(z):
    t=trial(g,z,v)
    q=layer(g,c,6,z)
    return q[:,np.r_[0,2:44]]+t
w=calc(z)
err=abs(w[:,np.r_[0,2:44]]-f(z)).max()
diag=[]
for a in z:
    h=.0002
    def div(t):return np.trace(f(a+t*np.eye(42))[:,1:])
    diag.append((8*(div(h)-div(-h))-div(2*h)+div(-2*h))/(12*h))
laperr=abs(np.array(diag)-w[:,1]).max()
print('parity',err,laperr,flush=True)
assert max(err,laperr)<1e-6
b=np.load(cache/'ref471000.npy')
q=calc(x)
K=5e5/g.r**2/g.n
grad=b[:,6:]+q[:,2:]
ell=(b[:,0]+q[:,0]).reshape(x.shape[:2])
E=(b[:,5]-K*(q[:,1]+((b[:,6:]+grad)*q[:,2:]).sum(1))).reshape(x.shape[:2])
gradE=(1e6/g.n/g.r*b[:,4]+K*(grad**2).sum(1)).reshape(E.shape)
old=layer(g,c,o,x)
D=(b[:,5]-K*(old[:,1]+((2*b[:,6:]+old[:,2:])*old[:,2:]).sum(1))+K*((q[:,2:]-old[:,2:])**2).sum(1)).reshape(E.shape)
np.testing.assert_allclose(D.mean(),json.load(open(out/'residual_long.json'))['energy']['energy'][0],atol=1e-7,rtol=0)
result=dict(local=descr(E),dirichlet=descr(D),diff=se(E-D),kinetic=se(E-gradE),log_rhat=rh(ell),derivative=err,laplacian=laperr)
print(result,flush=True)
save('precision',result)
