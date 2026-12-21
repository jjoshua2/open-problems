"""Exact cubic-energy measures on all conserving triads. Dimensionless filters."""
import sys,json
from pathlib import Path
sys.path.insert(0,'origins')
from phonons import modes,project,np
from scipy.optimize import minimize
dest=Path('lattice/data')
def choices(d,maximum):
    a=np.sqrt(2)
    z=2+np.array([-a,a])
    return dict(one=([.47],[4/3]),gem=([.2506,1.7965],[.6811,2.9467]) if d==3 else ([.311,2.182],[.842,3.504]),
        scaled=(np.array([.405,2.88])/maximum,np.array([1.10,4.68])/maximum),
        gl2=(z/(1.5*maximum),np.exp(z)*(4-z)/(6*maximum)))
def measure(d,m):
    x,L,k,w,A,T,U,phase,P,o,G=modes(d,m);n=len(x)
    J=(np.sin(phase)@T.reshape(n,-1)).reshape(T.shape)
    # Frequency bins for inexpensive quadrature. Use the bin's weighted mean.
    S=np.zeros(600000);B=S.copy();C=S.copy();low=10.;hi=0.
    for a in range(1,n,32):
        i=np.arange(a,min(a+32,n))[:,None];j=np.arange(1,n)[None,:]
        need=-k[i]-k[j];h=np.ravel_multi_index(np.moveaxis(need%m,-1,0),(m,)*d)
        if d==3:h+=m**3*((need//m).sum(-1)%2)
        u,v=np.nonzero(h);p=i[u,0];q=j[0,v];r=h[u,v]
        amp=project(J[p]+J[q]+J[r],(P[p],P[q],P[r]))
        t=o[p,:,None,None];s=o[q,None,:,None];b=o[r,None,None,:]
        O=t+s+b;W=amp**2/(48*n*n*t*s*b*O)
        ix=(O*1e5).astype(int).ravel()
        for buf,val in [(S,W),(B,W*O),(C,W*O*O)]:buf+=np.bincount(ix,val.ravel(),minlength=len(buf))
        low=min(low,O.min());hi=max(hi,O.max())
    y=S>0;O=B[y]/S[y];weights=S[y]/S.sum()
    def mean(p):return p@weights
    def columns(t):return np.exp(-np.outer(t,O))*O
    def fit(t):
        X=columns(t);p=X@weights;c=np.linalg.solve((X*weights)@X.T,p)
        return dict(time=list(t),weight=list(c),loss=1-c@p)
    def score(t,c):
        y=c@columns(t)
        return dict(time=list(t),weight=list(c),loss=mean((1-y)**2),low=(1-low*sum(np.exp(-low*np.asarray(t))*c))**2)
    solution={name:score(*v) for name,v in choices(d,o.max()).items()}
    solution['projected']=fit(solution['scaled']['time'])
    for t in [[.47],[.26,1.2]]:
        z=minimize(lambda x:fit(x)['loss'],t,method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-13))
        solution['opt'+str(len(t))]=fit(z.x)
    ans=dict(d=d,n=n,omega=o.max(),minimum=o[1:].min(),small=low,large=hi,energy=S.sum(),
        binvar=C.sum()/S.sum()-mean(O*O),mean=mean(O),filters=solution)
    print(d,n,round(low,4),[(k,round(v['loss']*1e6,2)) for k,v in solution.items()],solution['opt2'],flush=True)
    return ans
if __name__=='__main__':
    res=[]
    for d,m in [(3,3),(2,8),(2,12),(3,4),(3,6),(2,24),(2,32),(3,8)]:
        res.append(measure(d,m));(dest/'filters.json').write_text(json.dumps(res,indent=1))
