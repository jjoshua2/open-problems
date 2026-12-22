"""Compare motion along vs across same-spin rows on a signed zero-momentum crystal."""
from start import *
lib=ct.CDLL('./joint/deform.so');lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
def det(m,a,b,x):
    p=np.array([a,b],float);X=np.ascontiguousarray(x.reshape(-1,128));out=np.empty((len(X),131))
    lib.fermion(2,64,m.r,p.ctypes.data,m.s.site.ctypes.data,0,len(X),0,0,0,0.,X.ctypes.data,out.ctypes.data,None)
    return out
def run(id):
    m=Parent(id);y=bank('f'+id);seed=getj('f'+id)['seed']+47
    p=m.alt;n=m.n;d=m.d;h=y.shape[:2];M=h[0]*h[1]
    x=y[:,:,7:].reshape(M,n,d);v=y[:,:,4].ravel()
    # Reuse exactly the full translation proposal from lattice/translate.py.
    s=m.s
    L=s.L/s.m;L[0]*=2;inv=np.linalg.inv(L)
    rng=np.random.default_rng(seed);sigma=np.sqrt(2/(p[0]*n))
    z=rng.normal(size=(M,d))*sigma
    t=z@inv;t-=np.rint(t)
    mask=rng.random(M)<.03;t[mask]=rng.random((mask.sum(),d))-.5
    u=t@L
    density=np.zeros(M)
    for b in product(range(-2,3),repeat=d):density+=np.exp(-np.sum((u+np.asarray(b)@L)**2,1)/(2*sigma**2))
    density*=.97;density+=.03*(np.sqrt(2*np.pi)*sigma)**d/np.linalg.det(L)
    j=rng.choice([-1,0,1],M,p=[.04,.92,.04])
    xx=[x+(b-j[:,None])[:,None]*u[:,None,:]*.5 for b in [-1,0,1]]
    base=m.ev(p,x);d0=det(m,p[0],0.,x)
    np.testing.assert_allclose(base[:,0],y[:,:,0].ravel(),atol=1.e-7,rtol=0)
    # Translationally invariant factors and their derivatives need only one evaluation.
    assert np.all(d0[:,2]==base[:,2])
    parent=base-d0
    q=[det(m,p[0],0.,x1) for x1 in xx];a,b,c=q
    den=np.logaddexp(np.log(.92)+2*b[:,0],np.log(.04)+np.logaddexp(2*a[:,0],2*c[:,0]))
    def energy(t):
        return v-m.K*(parent[:,1]+t[:,1]+((parent[:,3:]+t[:,3:])**2).sum(1))
    np.testing.assert_allclose(energy(np.stack(q)[j+1,np.arange(M)]),y[:,:,5].ravel(),atol=1.e-6,rtol=0)
    def each(t):return leave(t.reshape(h))
    def calc(a,c):
        W=a[:,2]*c[:,2]*np.exp(a[:,0]+c[:,0]-den)/density
        E=each(W*(energy(a)+energy(c))*.5)/each(W)
        return E,dict(E=err(E),ess=W.mean()**2/(W*W).mean(),negative=np.mean(W<0),peak=np.max(abs(W))/abs(W.mean()))
    e,ref=calc(a,c)
    out=dict(parent=ref,precision=p[0],seed=seed)
    # Negative b allows electrons to move more easily along the row.
    for shift,anis in [(0.,-.09),(0.,.09),(-.09,0.),(.09,0.),(-.09,-.09),(-.09,.09)]:
        ch=[det(m,p[0]+shift,anis,xx[k]) for k in [0,2]]
        q,record=calc(*ch);record['gain']=err(e-q);out[str((shift,anis))]=record
    if id=='C32':
        def fd(d):
            pt=x[2].ravel();z=d*np.eye(128)
            a,b=np.split(det(m,p[0],-.09,np.r_[pt+z,pt-z]),2)
            return np.r_[(a[:,0]-b[:,0])/(2*d),np.trace(a[:,3:]-b[:,3:])/(2*d)]
        g=det(m,p[0],-.09,x[2])[0]
        out['derivative']=np.max(abs((4*fd(.0001)-fd(.0002))/3-np.r_[g[3:],g[1]]))
        assert out['derivative']<1.e-5
    store('def'+id,out);print(id,ref['E'],[np.round(o['gain'],3).tolist() for o in out.values() if type(o)==dict and 'gain' in o],flush=True)
if __name__=='__main__':
    for id in ['C32','C31','C30','C33']:
        while not (J/('f'+id+'.json')).exists():time.sleep(1)
        run(id)
