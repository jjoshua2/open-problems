"""No-walk Gaussian Coulomb integral, and a low-cost approximation to the cubic resolvent."""
from phonons import *
from scipy.optimize import minimize_scalar
def mean_coulomb(d,m,L,x,G,rs,cut):
    # Green function has zero spatial mean. Isolate background and self via the same lattice with one site.
    A=np.linalg.det(L);R=2*np.pi*np.linalg.inv(L.T)
    eps=np.linalg.eigvalsh(G[1:]).min()
    top=np.sqrt(2*cut*np.sqrt(max(rs))/eps)
    a=int(np.ceil(top/np.linalg.svd(R,compute_uv=False).min()))
    v=np.array(list(product(range(-a,a+1),repeat=d)))@R
    s=(v*v).sum(1);v=v[(s>0)&(s<top**2)]
    result=np.zeros(len(rs))
    for start in range(0,len(v),4096):
        q=v[start:start+4096]
        t=(q*q).sum(1)
        w=(4*np.pi/t if d==3 else 2*np.pi/np.sqrt(t))/A
        phase=np.cos(x[1:]@q.T)
        y=(G[1:].reshape(-1,d*d)@(q[:,:,None]*q[:,None,:]).reshape(len(q),-1).T)/2
        for i,r in enumerate(rs):result[i]+=(phase*np.exp(-y/np.sqrt(r))) .sum(0)@w/2
    if d==3:result-=1.4186487397403098/L[0,0]
    else:result-=1.106102586/m
    return result
def filters(k,phase,T,P,omega,m):
    n,d=k.shape
    J=(np.sin(phase)@T.reshape(n,-1)).reshape(T.shape)
    p,q=np.mgrid[1:n,1:n].reshape(2,-1)
    need=-k[p]-k[q];h=np.ravel_multi_index((need%m).T,(m,)*d)
    if d==3:h+=m**3*((need//m).sum(-1)%2)
    p,q,r=[a[h!=0] for a in (p,q,h)]
    amp=project(J[p]+J[q]+J[r],(P[p],P[q],P[r]))
    x=omega[p,:,None,None];y=omega[q,None,:,None];z=omega[r,None,None,:]
    w=(amp*amp/(48*n*n*x*y*z)).ravel();O=(x+y+z).ravel()
    full=(w/O).sum()
    def fit(nodes):
        f=np.exp(-np.outer(nodes,O));b=f@w
        H=(f*(w*O))@f.T
        a=np.linalg.solve(H,b)
        return dict(nodes=list(nodes),weights=a.tolist(),fraction=a@b/full)
    first=minimize_scalar(lambda t:-fit([t])['fraction'],bounds=(.05,2.),method='bounded')
    z=(4/3)*np.exp(-.47*O)
    fixed=(w@(2*z-O*z*z))/full
    return dict(fixed=fixed,best=fit([first.x]),universal=fit([.4]),two=fit([.2,1.]),three=fit([.15,.7,2.5]))
def run(d,m):
    x,L,k,w,A,T,U,phase,P,omega,G=modes(d,m)
    zpe=omega.sum()/(2*len(x))
    rs=np.array([30.,37.,40.,60.,90.,100.,120.,140.])
    mad=-.895929255681764 if d==3 else -1.106102586
    E=mean_coulomb(d,m,L,x,G,rs,33)
    E2=mean_coulomb(d,m,L,x,G,rs,26)
    err=max(abs(E-E2));assert err<1.e-9
    res=dict(d=d,n=len(x),error=err,filters=filters(k,phase,T,P,omega,m),data={})
    for r,e in zip(rs,E):
        res['data'][int(r)]=dict(gaussian=1e6*(e/r+zpe/2/r**1.5),harmonic=1e6*(mad/r+zpe/r**1.5),eta=(e-mad-zpe/2/np.sqrt(r))*r)
    print(d,m,err,res['filters'],res['data'][90],flush=True)
    return res
if __name__=='__main__':
    v=[run(d,m) for d,m in [(3,3),(2,8),(2,12)]]
    (dest/'gaussian.json').write_text(json.dumps(v,indent=1))
