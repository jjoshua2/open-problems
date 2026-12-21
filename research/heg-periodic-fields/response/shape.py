"""Change basis on fixed physical samples. Predict transport using only gradients."""
from features import *
from numpy.polynomial import Polynomial as Poly
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
lib=ct.CDLL('./response/radial.so')
lib.radial.argtypes=[I,I,I,I,V,I,V,V];lib.radial.restype=None
def radial(x,d,n,t,spec):
    a=np.ascontiguousarray(x.reshape(-1,n*d),float);z=np.empty((len(a),10+3*len(spec),1+n*d))
    b=np.array(spec,float)
    lib.radial(d,n,int(t),len(a),a.ctypes.data,len(b),b.ctypes.data,z.ctypes.data)
    return z
def design(root):
    x=.42-root
    return np.array([x*x,2*x,1.])
def solve3(b,H):
    x=Poly([0.,1.]);p=[x*x,2*x,Poly([1.])]
    B=sum(a*u for a,u in zip(b,p));Q=sum(u*v*H[i,j] for i,u in enumerate(p) for j,v in enumerate(p))
    eq=2*B.deriv()*Q-B*Q.deriv()
    roots=Poly(eq.coef[:5]).roots()
    opts=[(B(z.real)**2/Q(z.real),.42-z.real,-B(z.real)/Q(z.real)) for z in roots if abs(z.imag)<1.e-7 and Q(z.real)>0]
    best=max(opts)
    assert best[0]>=b[0]**2/H[0,0]-1.e-6
    return best
def schur(b,G,alpha):
    M=G[:10,10:];T=np.linalg.solve(G[:10,:10]+np.diag(alpha*G.diagonal()[:10]),M)
    return b[10:]-T.T@b[:10],G[10:,10:]-M.T@T
def summarize(b,G,d,r,spec,alpha=.006):
    h,S=schur(b,G,alpha);X=design(2/(d+1));lam=r/(d+1)
    a=[]
    for i,(R,powr) in enumerate(spec):
        k=slice(3*i,3*i+3);q=S[k,k];H=q+alpha*G[10:,10:][k,k]
        score,root,level=solve3(h[k],H)
        raw=-h[k]@X/(X@H@X)
        bfit=-(2*h[k]@X*lam+X@H@X*lam**2)
        z=solve3(-lam*S[k,:3]@X,H)
        w=design(z[1])*z[2];pred=-(2*h[k]@w+w@H@w)
        a.append([root,level,R*np.sqrt(max(root,0)),raw,score,bfit,z[1],z[2],pred])
    return np.array(a)
def gather(key,rs):
    y=bank(key);d,n,t=geom(y)
    spec=[(3,3),(2.5,3),(2.75,3),(3,4),(3,5)]+([] if d==3 else [(3.25,3),(3.5,3)])
    k=5.e5/n/rs**2;num=10+3*len(spec)
    M=np.zeros((len(y),num,num));F=np.zeros((len(y),num));B=F.copy();hist=np.zeros((len(y),160))
    L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    H=lattice(2,'crystal')[1] if t else np.eye(d)*L
    bins=np.arange(161)*.02
    E=y[:,:,5].mean(1)
    for i,row in enumerate(y):
        for j in range(0,len(row),96):
            a=row[j:j+96];z=radial(a[:,7:],d,n,t,spec)
            if i+j==0:np.testing.assert_allclose(z[:8,:13],calc(a[:8,7:],d,n,t)[:,np.r_[:10,20:23]],rtol=1e-8,atol=1e-10)
            g=z[:,:,1:];M[i]+=k*(g@g.transpose(0,2,1)).sum(0)
            B[i]+=z[:,:,0].T@(a[:,5]-E.mean());F[i]+=z[:,:,0].sum(0)
            x=a[:,7:].reshape(-1,n,d)@np.linalg.inv(H)
            v=x[:,::5,None,:]-x[:,None,:,:]
            dist=np.sqrt((((v-np.rint(v))@H)**2).sum(-1))
            hist[i]+=np.bincount((dist.ravel()/.02).astype(int),minlength=160)[:160]
    hist[:,0]=0
    gr=hist.mean(0)/np.diff(bins**d)/y.shape[1]/len(range(0,n,5))
    lim=min(3.04 if d==3 else 3.16,L/2)
    smooth=gaussian_filter1d(gr,3.5);r=bins[:-1]+.01
    lo=find_peaks(-smooth,prominence=.01)[0];hi=find_peaks(smooth,prominence=.01)[0]
    ix=lambda u:[float(r[i]) for i in u if 1.25<r[i]<lim-.07]
    F/=y.shape[1];B/=y.shape[1];M/=y.shape[1]
    def single(indices,alpha=.006):
        b=B[indices].mean(0)-F[indices].mean(0)*(E[indices].mean()-E.mean())
        return summarize(b,M[indices].mean(0),d,rs,spec,alpha)
    ids=np.arange(len(y))
    val=single(ids);jack=np.array([single(ids[ids!=i]) for i in ids])
    se=jack.std(0)*np.sqrt(len(ids)-1)
    obj=dict(spec=spec,peaks=ix(hi),minima=ix(lo),g=smooth.tolist(),values=val.tolist(),se=se.tolist(),
             keys=['root','lambda','zero_rs','constrained_lambda','score','rule_score','geometry_root','geometry_lambda','geometry_score'],
             unregularized=single(ids,0).tolist(),first=single(ids[:len(y)//2]).tolist(),second=single(ids[len(y)//2:]).tolist())
    print(key,'peaks',ix(hi),ix(lo),'\n',np.round(val,3),'\n',np.round(se[0],3),flush=True)
    dump('shape'+key,obj)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        k,r=arg.split(':');gather(k,int(r))
