"""Independent dense amplitudes for fitted models on all 48 archived neighborhoods."""
import sys, json, pathlib, numpy as np, hashlib
from pilot import bind,lib,C,ptr,integer
import time
n=int(sys.argv[1])
t,m,s,w=bind(n)
path=pathlib.Path(f'{n}state.dat')
params=json.loads(pathlib.Path(f'result{n}.json').read_text())
mean,sigma,intercept,slope,tau=params['pc']
size=n//2
i,j=np.fromfile(path,'<i4',384,offset=40).reshape(2,-1)
K=np.zeros((n,n)); K[i,j]=K[j,i]=np.fromfile(path,'<f8',192,offset=40+384*4)
f=np.fromfile(path,'<f8',n*n,offset=40+384*4+192*8).reshape(n,n)
np.savez(f'guide{n}.npz',f=f,K=K,m=m,t=t,s=s,w=w)
def amp(x):
    up,down=np.where(x>0)[0],np.where(x<0)[0]
    A,B,C,D=[f[np.ix_(q,r)] for q,r in [(up,up),(up,down),(down,up),(down,down)]]
    ph,lg=np.linalg.slogdet(B)
    inv=np.linalg.inv(B)
    M=np.array([[D@inv,C-D@inv@A],[-inv,inv@A]])
    P=M[0,0]*M[1,1]-M[0,1]*M[1,0]
    ku,kd,kk=K[np.ix_(up,up)],K[np.ix_(down,down)],K[np.ix_(down,up)]
    field=K@x
    g=-.5*kk
    diag=.125*x@field
    u=np.sum(g*P)+diag-m
    cof=g*np.array([[M[1,1],-M[1,0]],[-M[0,1],M[0,0]]])
    Y=np.einsum('abqp,acqi->bcpi',cof,M,optimize=True)
    Z=g.T@P
    diff=np.sum(Z*Z.T)-np.sum(Y*Y.transpose(1,0,3,2))
    shift=-.5*(field[up][None,:]-field[down][:,None]+2*kk)
    diff+=np.sum(g*(P*shift+.5*(kd@P+P@ku)-.5*kk))
    return ph*(-1)**int(up.sum()),lg,u,diff-w+u*u,diag
x=np.load(f'{n}configs.npz')['x']
r=np.array([amp(a) for a in x])
rows=[]; features=[]; offset=0
while offset<len(x):
    y=x[offset]; end=offset+1+(y[i]!=y[j]).sum()
    phase,lg,u,v,d=r[offset:end].T
    def h(z):
        return (d[0]-m)*z[0]+.5*np.dot(phase[1:]*phase[0]*np.exp(lg[1:]-lg[0]),z[1:])
    # Explicit final application in every column with a transported function.
    a=(u-mean)*.25/sigma
    b=(v-intercept-slope*u)*.25/tau
    den=1+a[0]**2+b[0]**2
    c=a*a/(1+a*a); e=a*c; z=d/48
    A=a[0]; B=b[0]
    cube=np.array([A*A,A*B,B*B,A**3,A*A*B,A*B*B,B**3])/den
    features.append([1,u[0],v[0],0,*cube,c[0],e[0],h(c),h(e),
            z[0],z[0]*A,z[0]*B,h(z),z[0]**2,z[0]**2*A,z[0]**2*B,h(z*z),
            z[0]**3,z[0]**3*A,z[0]**3*B,h(v)])
    rows.append(offset)
    offset=end
assert offset==len(x) and len(rows)==48
host=C.CDLL('./host.so')
host.qmbl_init.argtypes=[C.c_char_p]
host.logpsi.restype=None
host.logpsi.argtypes=[ptr,integer,integer,ptr,ptr]
for arm in (1,2,3):
    a=np.ascontiguousarray(x[rows],np.int8)
    wgt=np.array(params['models'][str(arm)]['weights'])
    assert wgt[3]==0
    factor=np.array(features)@wgt
    expected=r[rows,1]+np.log(abs(factor))+1j*np.pi*(r[rows,0]*factor<0)
    p=pathlib.Path(f'host-{n}-{arm}.dat')
    assert host.qmbl_init(str(p).encode())==0
    re=np.empty(len(a)); im=np.empty(len(a))
    host.logpsi(a.ctypes.data,len(a),n,re.ctypes.data,im.ctypes.data)
    err=np.max(abs(np.expm1(re+1j*im-expected)))
    print('DENSE',n,arm,err,hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
    assert err<1.e-6
    np.savez(f'ref-{n}-{arm}.npz',x=a,logpsi=expected)
