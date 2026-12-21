import sys
sys.path.insert(0,'cycles')
from big import *
from scipy.linalg import eigh
from itertools import combinations
rootm=Path('melt/data')
# Smooth first-shell bond weights. Real-space length in units of rs.
def features(x,radial=False):
    B,n,_=x.shape
    L=np.sqrt(np.pi*n)
    i,j=np.triu_indices(n,1)
    d=x[:,i]-x[:,j];d-=L*np.rint(d/L)
    rr=(d*d).sum(-1)
    b,a=np.where(rr<3.3**2)
    I=i[a];J=j[a];D=d[b,a];r=np.sqrt(rr[b,a])
    s=np.where((I<n//2)==(J<n//2),1.,-1.)
    t=np.clip((3.3-r),0,1)
    u=r*r/(2*np.pi/np.sqrt(3))
    w=u**3*np.exp(3-3*u)
    dw=w*((6-6*u)/r*t**3*(10-15*t+6*t**2)-30*t**2*(1-t)**2)
    w=w*t**3*(10-15*t+6*t**2)
    z=(D[:,0]+1j*D[:,1])/r
    def add(q):
        return np.bincount(b,q,minlength=B)
    def rows(q):
        def part(q):
            return (np.bincount(b*n+I,q,minlength=B*n)+np.bincount(b*n+J,q,minlength=B*n)).reshape(B,n)
        return part(q.real)+1j*part(q.imag)
    def gradient(rad,ang):
        g=(D*rad[:,None]+D[:,::-1]*[-1,1]*ang[:,None])/r[:,None]
        return np.stack([(np.bincount(b*n+I,h,minlength=B*n)-np.bincount(b*n+J,h,minlength=B*n)).reshape(B,n) for h in g.T],2)
    fields=[];grads=[];aux={}
    for m,spin in [(2,False),(2,True),(6,False)]:
        phase=z**m
        h=phase*(s if spin else 1)
        A=rows(w*h)
        R=A.sum(1)/2
        # Local and coherent intensities. Global sums count each bond once.
        for q,F in [(A[b,I]+A[b,J],(abs(A)**2).sum(1)),(R[b],abs(R)**2)]:
            y=2*q.conj()*h/n
            fields.append(F/n)
            grads.append(gradient(y.real*dw,-m*y.imag*w/r))
        # Balanced spin permutation mean for same, incident and disjoint edges.
        if spin:
            W=add(w*w)
            adj=(abs(rows(w*phase))**2).sum(1)-2*W
            dis=abs(add(w*phase.real)+1j*add(w*phase.imag))**2-W-adj
            aux['spinExcess']=(abs(R)**2-W+adj/(n-1)-3*dis/((n-1)*(n-3)))/n
        if m==6:
            aux['sixLocal']=(abs(A/6)**2).mean(1)
            aux['sixGlobal']=abs(R/(3*n))**2
            aux['sixAxis']=(R.real**2-R.imag**2)/(3*n)**2
            aux['sixDistinct']=(abs(R)**2+add(w*w)-(abs(A)**2).sum(1))/(3*n)**2
    if radial:
        fields.append(2*add(w*w)/n)
        grads.append(gradient(4*w*dw/n,np.zeros_like(w)))
    return np.stack(fields,1),np.stack(grads,1).reshape(B,len(fields),2*n),aux

def test(item):
    n,r=map(int,item.split('_'))
    y=np.load(cache/('panel'+item+'.npy'))
    shape=y.shape[:2];X=y[:,:,7:].reshape(-1,n,2).copy()
    eps=2.e-6;I=np.eye(2*n).reshape(-1,n,2)*eps
    fd=(features(X[0]+I)[0]-features(X[0]-I)[0])/(2*eps)
    err=abs(fd.T-features(X[:1])[1][0]).max()
    assert err<1e-6
    import draw
    p=draw.weights2(n,r)
    base=p['base'];g=SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi),p=base)
    # Recover grad U from target and bare SJB.
    import draw
    par=draw.pack(g,p)
    def grad(trial):
        z=np.empty((len(X),6+2*n))
        targets.native.sample(2,n,n//2,r,base.ctypes.data,0,len(X),0,0,0,0.,X.ctypes.data,z.ctypes.data,trial,None)
        return z
    T=grad(par.ctypes.data);bare=grad(None);U=T[:,6:]-bare[:,6:]
    K=5e5/n/r**2
    np.testing.assert_allclose(T[:,5],bare[:,5]+K*(U*U).sum(1),atol=1e-7)
    e=T[:,5]
    F=[];Q=[];C=[];obs={}
    modes2=np.array([(i,j) for i in range(0,12) for j in range(-11,12) if (i,j)>(0,0) and abs(np.hypot(i,j)*2*np.pi/g.L-np.sqrt(8*np.pi/np.sqrt(3)))<.50])
    for pos in range(0,len(X),128):
        x=X[pos:pos+128]
        f,G,d=features(x);F.append(f);Q.append(K*(G@G.transpose(0,2,1)))
        C.append(K*(G@U[pos:pos+len(x),:,None])[:,:,0])
        S=abs(np.exp((2j*np.pi/g.L)*(x@modes2.T)).sum(1))**2/n
        d['diffraction']=S
        for key,val in d.items():obs.setdefault(key,[]).append(val)
    S=np.vstack(obs.pop('diffraction')).reshape(*shape,-1)
    im=S.mean((0,1)).argmax()
    a=dict(err=err,logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean(),modes=modes2.tolist(),peakMode=modes2[im].tolist(),peak=descr(S[:,:,im]),ring=descr(S.mean(2)),energy=descr(e.reshape(shape)))
    for key,val in obs.items():a[key]=descr(np.concatenate(val).reshape(shape))
    F=np.vstack(F);Q=np.vstack(Q);C=np.vstack(C)
    a['fits']=fit(F,Q,C,e,shape)
    print(item,[(k,np.round(a[k]['energy'],6)) for k in ['sixLocal','sixGlobal','sixDistinct','spinExcess','peak','ring']],flush=True)
    print([(k,np.round(z['gain'],3)) for k,z in a['fits'].items()],flush=True)
    (rootm/('bonds'+item+'.json')).write_text(json.dumps(a,indent=1))
def fit(F,Q,C,e,shape):
    # Project H-E into 1,F. Evaluate both linear and strictly positive versions.
    m=len(e)//2
    mu=F[:m].mean(0);F=F-mu
    A=np.column_stack([np.ones(len(F)),F])
    V=A[:m];Y=np.column_stack([np.zeros(m),C[:m]])
    H=(V.T*(e[:m]-e[:m].mean()))@V+V.T@Y+Y.T@V
    H[1:,1:]+=Q[:m].sum(0)
    S=V.T@V
    def tab(a,b):return np.stack([a,b],1).reshape(shape[0]//2,shape[1],2)
    ref=tab(np.ones(m),e[m:])
    out={}
    for label,ids in [('charge',[1,2]),('spin',[3,4]),('six',[5,6]),('local',[1,3,5]),('global',[2,4,6]),('all',list(range(1,7)))]:
        ii=np.ix_([0]+ids,[0]+ids)
        d,U=eigh(H[ii],S[ii])
        u=np.zeros(F.shape[1])
        u[np.array(ids)-1]=U[1:,0]/U[0,0]
        a=F[m:]@u;b=C[m:]@u;q=np.einsum('i,bij,j->b',u,Q[m:],u)
        w=(1+a)**2
        gain=pair(ref,tab(w,w*e[m:]+2*(1+a)*b+q))
        w=1+2*a+2*a*a
        positive=pair(ref,tab(w,w*e[m:]+2*(1+2*a)*b+q*(1+2*a)**2/w))
        out[label]=dict(gain=positive,linear=gain,pred=-d[0],ess=w.mean()**2/(w*w).mean(),u=u.tolist(),mu=mu.tolist())
    return out
if __name__=='__main__':
    for i in sys.argv[1:]:test(i)
