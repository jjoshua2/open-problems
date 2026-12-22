"""Reparameterize the *old function* before optimizing on the new basis."""
from optimize import *
def spinbasis(a,c):
    # Finite, balanced closed-shell reference and static Gaussian tilt
    n=a.n;d=a.d
    modes=sorted(product(range(-6,7),repeat=d),key=lambda z:sum(i*i for i in z))
    def sq(z):return sum(i*i for i in z)
    assert sq(modes[n//2-1])<sq(modes[n//2])
    occ=set(modes[:n//2])
    free=np.array([1.-sum(tuple(k+q) in occ for k in occ)/(n//2) for q in a.u])
    s0=np.bincount(a.F[:,3],weights=free)/np.bincount(a.F[:,3])
    ss=1.+c[a.S]/np.bincount(a.F[:,3])
    kf=np.sqrt(2.) if d==2 else (9*np.pi/4)**(1/3)
    x=a.qs/kf
    return s0,ss,dict(gaussian=.5*(1/s0-1/ss),long=np.exp(-x*x/2)/s0,
        peak=x**2*np.exp(-x*x/2),hole=x**4*np.exp(-x*x/2),constant=np.ones_like(x))
def refine(id):
    a=initcase(id);data=dataset(a);h=split(data,0);c=h[1].mean((0,1))
    tr=Paired(a,h,c);va=Paired(a,split(data,1),c)
    s0,ss,shapes=spinbasis(a,c);rows={};vv={};identity=np.eye(len(c))
    def rec(name,t,ref=None):
        v,res=va.calc(t);vv[name]=v
        res.update(train=tr.calc(t)[1]['gain'][0],t=t,offset=tr.w0-c@t)
        if ref:res.update(extra=err(v-vv[ref]),ref=ref)
        rows[name]=res
    # Exact differential metric for replacing asinh(F t). c and w0 held fixed.
    val,d,j=gate2(tr.x,0)
    G=np.einsum('a,aij->ij',d*d,tr.Q)
    X=tr.f.T@((d*j)[:,None]*tr.q0)
    G=(G+X+X.T+tr.f.T@((j*j*tr.norm0)[:,None]*tr.f))/tr.M
    b=tr.f.T@(d*(tr.e-tr.e.mean()))/tr.M
    assert np.max(abs(b-tr.calc(a.t,detail=True)[2]))<1.e-7
    def fit(key,spin=None,rs=5.,rp=.012,rz=.05,lam=None,cut=4.5,scut=4.5,only=False):
        # Solve for final coefficients in a new span with optional fixed new lambda.
        idx,r=design(a,key,cut,None,pc=rp,ps=rz)
        old=a.t.copy();old[a.raw[a.ref]]=0.
        if lam!=None:
            old[a.raw[key]]=lam
            idx=np.delete(idx,31);r=np.delete(r,31)
        U=identity[:,idx]
        if only:old=a.t.copy();U=U[:,:0];r=r[:0]
        if spin:
            A=identity[:,a.S[a.qs<scut]]
            if spin!='full':
                A=A@np.array([shapes[k][a.qs<scut] for k in spin.split('+')]).T
            U=np.c_[U,A];r=np.r_[r,[rs]*A.shape[1]]
        H=U.T@G@U
        rhs=U.T@(G@(a.t-old)-b)
        return old+U@np.linalg.solve(H+np.diag(r*H.diagonal()),rhs)
    key='P30' if a.d==2 else 'D50'
    for k in (['P05','P30','P50','B30','B50'] if a.d==2 else ['D45','D05','D30','D50','D15','P05','P30','P50','B50']):
        rec(k,fit(k),a.ref if k!=a.ref else None)
        rec(k+'fix',fit(k,lam=.58),k)
        rec(k+'zero',fit(k,lam=0.),k)
        x=rows[k]
        print(id,k,'gain lambda fix zero',np.round([*x['gain'],x['t'][a.raw[k]],rows[k+'fix']['extra'][0],rows[k+'zero']['extra'][0]],4),flush=True)
    rec('baseline',fit(a.ref,lam=a.t[a.raw[a.ref]]))
    for rs in [.3,1.,5.,10.]:
        spin='full'+str(rs);o='only'+str(rs)
        rec(o,fit(key,'full',rs,only=True))
        rec(spin,fit(key,'full',rs),key)
        rows[spin]['interaction']=err(vv[spin]-vv[key]-vv[o])
    for name in ['gaussian','long','peak','hole','long+peak','long+peak+hole','constant']:
        rec(name,fit(key,name,rs=.3),key)
    for cut in [0.,1.5,2.5,3.,3.5,4.,5.6]:
        rec('charge'+str(cut),fit(key,cut=cut),key)
        if cut:rec('spin'+str(cut),fit(key,'full',scut=cut),'full5.0')
    for name in ['full5.0','gaussian','long','peak','hole','long+peak','long+peak+hole','charge5.6']:
        print(id,name,np.round(rows[name]['extra'],4),flush=True)
    put('refine'+id,dict(s0=s0,ss=ss,shapes=shapes,rows=rows))
if __name__=='__main__':
    for id in sys.argv[1:]:refine(id)
