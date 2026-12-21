"""Ratio diagnostic, leave one training chain out. No selected density exponents."""
from solve import *
def run(tag):
    f,c,q,e,wt=unpack(tag)
    h=e.shape;h=(h[0]//2,h[1]);e=e.ravel();m=len(e)//2
    def ratio(ix):
        v=f[:m,:2][ix];W=wt[:m][ix];W=W/W.sum()
        mean=W@v;a=v-mean;b=c[:m,:2][ix];z=e[:m][ix];z=z-W@z
        F=W@(z[:,None]*a+b);G=np.einsum('b,bij->ij',W,q[:m,:2,:2][ix])
        H=(a.T*(z*W))@a+(a.T*W)@b+(b.T*W)@a+G;S=(a.T*W)@a
        K=np.eye(3);K[1:,1:]=S
        Y=np.zeros((3,3));Y[1:,1:]=H;Y[0,1:]=Y[1:,0]=F
        l,U=eigh(Y,K);t=U[1:,0]/U[0,0];A=H-l[0]*S
        geom=-A[0,1]/A[0,0];force=-F[0]/(A[0,0]*t[1]);delta=-np.linalg.solve(G,F)
        return np.array([-G[0,1]/G[0,0],geom,force,t[0]/t[1],delta[0]/delta[1],*t])
    chains=np.arange(m)//h[1]
    r=np.array([ratio(chains!=i) for i in range(-1,h[0])])
    z={k:jk(v) for k,v in zip(['kinetic','matrix','force','energy','approx','t0','t1'],r.T)}
    z['ratioRange']=[r[1:,3].min(),r[1:,3].max()]
    w=wt[:m]/wt[:m].sum();a=f-w@f[:m]
    G=(w@q[:m].reshape(m,-1)).reshape(26,26)
    F=w@((e[:m]-w@e[:m])[:,None]*a[:m]+c[:m])
    def table(w,t):return np.stack([w,w*t],1).reshape(*h,2)
    ref=table(wt[m:],e[m:])
    res={}
    for key,ids in [('two',[0,1]),('geom',[i for i in range(26) if i%13 in [0,1,2,7,8]]),('full',[i for i in range(26) if i%13 not in (9,12)])]:
        u=np.zeros(26);u[ids]=-np.linalg.solve(G[ids][:,ids],F[ids])
        W,p=gate(a[m:]@u,'fifth')
        t=table(wt[m:]*W,e[m:]+2*p*(c[m:]@u)+p*p*np.einsum('i,bij,j->b',u,q[m:],u))
        res[key]=dict(gain=diff(ref,t),ess=t[:,:,0].mean()**2/(t[:,:,0]**2).mean(),weights=u.tolist())
    z['oneStep']=res
    print(tag,np.round(z['energy'],5),np.round(z['approx'],5),np.round(res['full']['gain'],3),flush=True)
    return z
if __name__=='__main__':
    (dest/'response.json').write_text(json.dumps({tag:run(tag) for tag in sys.argv[1:]},indent=1))
