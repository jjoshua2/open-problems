from features import *
from scipy.linalg import eigh
def jk(z):
    return [z[0],z[1:].std()*np.sqrt(len(z)-2)]
def est(tab):
    z=tab.sum(1);s=np.vstack([z.sum(0),z.sum(0)-z])
    return s[:,1]/s[:,0]
def diff(u,v):return jk(est(u)-est(v))
def gate(x,l):
    if l=='poly':
        w=1+2*x+2*x*x
        return w,(1+2*x)/w
    if l=='exp':return np.exp(2*x),np.ones_like(x)
    h=1/np.hypot(1,x);v=np.arcsinh(x);p=h
    if l=='fifth':
        v+=(x*h)**3/6;p=p+.5*x*x*h**5
    return np.exp(2*v),p
def unpack(tag):
    z=np.load(cache/('star'+tag+'.npz'))
    return z['f'],z['c'],z['q'],z['e'],z['wt']
def fit(tag):
    f,c,q,e,wt=unpack(tag)
    h=e.shape;e=e.ravel();m=len(e)//2
    w=wt[:m]/wt[:m].sum();mu=w@f[:m];f=f-mu;av=w@e[:m]
    a=np.column_stack([np.ones(m),f[:m]]);b=np.column_stack([np.zeros(m),c[:m]])
    g=(w@q[:m].reshape(m,-1)).reshape(q.shape[1:])
    H=(a.T*(w*(e[:m]-av)))@a+(a.T*w)@b+(b.T*w)@a
    H[1:,1:]+=g;S=(a.T*w)@a
    I=np.eye(len(mu))
    def eigen(M):
        J=np.zeros((len(M)+1,len(mu)+1));J[0,0]=1;J[1:,1:]=M
        d,V=eigh(J@H@J.T,J@S@J.T)
        return (V[1:,0]@M/V[0,0]),-d[0]
    def tab(W,T):return np.stack([W,W*T],1).reshape(h[0]//2,h[1],2)
    ref=tab(wt[m:],e[m:]);tabs={};models={}
    def score(key,u,l,pred=None):
        ids=np.where(u!=0)[0];v=u[ids]
        x=f[m:,ids]@v;W,p=gate(x,l);W*=wt[m:]
        qv=sum(v[i]*(q[m:,k,:][:,ids]@v) for i,k in enumerate(ids)) if len(v) else 0
        T=tab(W,e[m:]+2*p*(c[m:,ids]@v)+p*p*qv)
        tabs[key]=T
        models[key]=dict(gain=diff(ref,T),pred=pred,ess=W.mean()**2/(W*W).mean(),peak=W.max()/W.mean(),low=float(np.mean(x<-.5)),
             ids=ids.tolist(),coef=v.tolist(),gate=l)
    out=dict(mu=mu.tolist(),model=models)
    for pref,i in [('old',0),('tight',13)]:
        ix=np.arange(i,i+2);G=g[ix][:,ix]
        beta=-G[0,1]/G[0,0]
        R2=beta**2*G[0,0]/G[1,1]
        A=q[:m,i,:][:,[i,i+1,i+9,i+12]]*wt[:m,None]
        A=A.reshape(h[0]//2,h[1],4).sum(1)
        A=np.vstack([A.sum(0),A.sum(0)-A]);A/=A[:,:1]
        B=G.copy()
        def remain(j):
            a=g[ix,i+j];return 1-a@np.linalg.solve(B,a)/g[i+j,i+j]
        out[pref]=dict(beta=jk(-A[:,1]),R2=R2,P=jk(A[:,2]),Pscalar=jk(A[:,3]),image=jk(A[:,2]-A[:,3]),imbalance=jk(-A[:,1]-A[:,2]),
            remaining=[remain(j) for j in range(2,12)],metric=G.tolist(),force=H[0,1+ix].tolist(),H=H[1+ix][:,1+ix].tolist(),S=S[1+ix][:,1+ix].tolist())
        for k,M in [('beta',[beta*I[i]+I[i+1]]),('tie',[I[i]/6+I[i+1]]),('ideal',[I[i]/5+I[i+1]]),('both',I[ix])]:
            u,p=eigen(M);score(pref+k,u,'poly',p)
            if k=='both':
                for l in ('asinh','fifth','exp'):score(pref+l,u,l)
                out[pref]['ratio']=u[i]/u[i+1]
        for k,extra in dict(d2=[2],s1=[4],s2=[5],spin=[4,5],signed=[3,4,5],d=[6],pair=[10,11],five=[7,8],p=[9],mix=[2,3,4,5,6,7,8,10,11]).items():
            u,p=eigen(I[[i,i+1]+[i+j for j in extra]]);score(pref+k,u,'poly',p)
    for k,ids in dict(both=[0,1,13,14],p=[0,1,9,13,14,22],spin=[0,1,4,5,13,14,17,18],geom=[0,1,2,7,8,13,14,15,20,21],all=[j for j in range(26) if j%13 not in (9,12)]).items():
        u,p=eigen(I[ids]);score(k,u,'poly',p)
        for l in ['fifth','asinh']:score(k+l,u,l)
    for name,spin in dict(twoSpin=[6,10,11],fourSpin=[3,4,5],spectator=[6],pairOnly=[10,11],
                          dipoles=[6,10],quadrupoles=[11],pairDipole=[10],signedQuad=[5]).items():
        ids=[j for j in range(26) if j%13 in [0,1,2,7,8]+spin]
        u,p=eigen(I[ids]);score(name,u,'fifth',p)
    if tag in ['direct74','hold74_30']:
        for l in ['poly','fifth','asinh','exp']:score('fixed'+l,-.009*(I[0]/6+I[1]),l)
    out['relative']={k:diff(tabs['oldboth'],T) for k,T in tabs.items()}
    out['time']={k:[diff(s,t) for s,t in zip(np.split(ref,2,1),np.split(tabs[k],2,1))] for k in ['oldboth','tightboth','both','all']}
    out['within']={prefix+k:diff(tabs[prefix+'both'],tabs[prefix+k]) for prefix in ['old','tight'] for k in ['beta','tie','ideal','spin','s1','s2','d','pair','d2','five','mix','p']}
    (dest/(tag+'.json')).write_text(json.dumps(out,indent=1,allow_nan=False))
    print(tag,*(np.round(models[k]['gain'],3) for k in ('oldboth','tightboth','both','geom','all')),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:fit(tag)
