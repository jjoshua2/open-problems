"""Transfer the exact same N=64 radial model to three half-twists at N=120."""
from start import *
from cells import a
from scipy.special import jv
U=np.array([[10,0],[-10,12]])
L=U@a
lib=ct.CDLL('./joint/large.so');lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
def bonds(x):
    i,j=np.tril_indices(120,-1);s=np.where((i<60)==(j<60),1.,-1.)
    v=x[:,i]-x[:,j];w=np.rint(v[:,:,1]/L[1,1])
    v-=w[:,:,None]*L[1];v[:,:,0]-=np.rint(v[:,:,0]/L[0,0])*L[0,0]
    z=(v[:,:,0]+1j*v[:,:,1])*np.exp(1j*np.pi/6)
    rad=(abs(z)/3.6)**2
    b=(z/1.8)**2*(np.maximum(1-rad,0)/.75)**3
    spin=b@s/120;charge=b.sum(1)/120
    g=np.array([[1,0],[0,1],[1,1]])@(2*np.pi*np.linalg.inv(a.T))
    rho=np.exp(1j*x@g.T).sum(1)
    return np.column_stack([spin.real,spin.imag,charge.real,charge.imag,(abs(rho)**2).mean(1)/120])
def run(t,seed,settings=(16,512,2400,5)):
    tag='twist'+str(t[0])+str(t[1])+'_'+str(seed)
    n=120;r=32;co=np.array(result('altinterpfluid64_32')[-1]['params'])
    co[[39,72]]*=120/64
    p=co[:-16].copy()
    v=(np.array(list(product(range(-10,11),repeat=2)))+.5*np.array(t))@(2*np.pi*np.linalg.inv(L.T))
    ix=np.argsort((v*v).sum(1));assert np.linalg.norm(v[ix[60]])>np.linalg.norm(v[ix[59]])+1.e-6
    w=v[ix[:60]]
    half=w[(w[:,0]>1.e-9)|((abs(w[:,0])<=1.e-9)&(w[:,1]>0))]
    assert len(half)==30
    d=w[:,None]-w[None];z=3.6*np.linalg.norm(d,axis=2)
    F=48*3.6**4*jv(6,z)/np.where(z==0,1,z)**4/(1.8**2*.75**3)
    q=2/(n*n)*(F*np.exp(2j*(np.arctan2(d[:,:,1],d[:,:,0])+np.pi/6))).sum()
    base=np.array(json.load(open('return/weights.json'))['74_20']['base'])
    site=np.r_[half.ravel(),base[-1]/20,co[-16:]]
    chains,saves,burn,thin=settings
    rng=np.random.default_rng(seed);x=rng.random((chains,n,2))@L
    sites=np.array(list(product(range(10),range(12))))@a
    for i in range(1,chains,2):x[i]=rng.permutation(sites)+.27*rng.normal(size=(n,2))
    def runlib(X,seed):
        X=np.ascontiguousarray(X.reshape(-1,240));h=len(X)
        Y=np.empty((h,saves,247) if seed else (h,243))
        lib.fermion(2,120,r,p.ctypes.data,site.ctypes.data,seed,h,burn,saves,thin,.152,X.ctypes.data,Y.ctypes.data,None)
        assert np.isfinite(Y).all()
        return Y
    x0=x[1].copy();v=x0.ravel();eps=1.e-5
    dx=eps*np.eye(240);l=runlib(v,0)[0]
    A,B=np.split(runlib(np.r_[v+dx,v-dx],0),2)
    grad=float(np.max(abs((A[:,0]-B[:,0])/(2*eps)-l[3:]))/(1+abs(l[3:]).max()))
    for j in range(2):
        u=x0.copy();u[4]+=L[j];s=runlib(u,0)[0]
        assert abs(l[0]-s[0])<2.e-7 and l[2]==s[2]*(-1)**t[j]
    assert grad<2.e-4,grad
    Y=runlib(x,seed)
    z=Y[:,:,7:].reshape(-1,n,2)
    O=np.vstack([bonds(z[i:i+48]) for i in range(0,len(z),48)]).reshape(chains,saves,5)
    names=['spinRe','spinIm','chargeRe','chargeIm','bragg']
    rec=dict(settings=list(settings),grad=grad,cell=U.tolist(),seed=seed,twist=t,free=[q.real,q.imag],acceptance=Y[:,-1,6].mean())
    for name,v in zip(names,O.transpose(2,0,1)):
        a0,b0=np.split(v,2,axis=1)
        rec[name]=dict(value=stat(v),time=delta(a0-b0),start=delta(v[::2]-v[1::2]))
    store(tag,rec);print(tag,rec,flush=True)
if __name__=='__main__':
    for k,t in enumerate([[1,0],[1,1],[0,1]]):run(t,145100000+k*1000)
