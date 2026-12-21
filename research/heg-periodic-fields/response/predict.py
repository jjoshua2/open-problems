"""Predict first-half shape from pair amplitudes alone. Hold out all other chains."""
from reduced import *
def test(tag,r):
    y,src=parts(tag,r);d,n,t=geom(y)
    h=len(y)//2;rho=5.e5/(n*r*r)
    # The native sampler already stored V. No local kinetic energy enters scalar predictions.
    tr=y[:h,::2];v=y[h:,::2];alpha=.006
    cols=np.arange(13)
    a=feature(tr,r,cols,lambda x,d,n,t:radial(x,d,n,t,[(3,3)]))
    test=feature(v,r,cols,lambda x,d,n,t:radial(x,d,n,t,[(3,3)]))
    b,G,cen=moments(a)
    U=src(tr[:,:,7:]).reshape(*tr.shape[:2],-1)
    V=tr[:,:,4]*(1. if t else 1e6/n/r)
    b0=moments((V-rho*(U[:,:,1]+U[:,:,3]),*a[1:]))[0]
    T=-np.linalg.solve(G[:10,:10]+alpha*np.diag(G.diagonal()[:10]),G[:10,10:])
    def point(z):
        B,H=schur(z,G,alpha)
        return solve3(B,H+alpha*G[10:,10:])[1:]
    ans={};D={}
    for k,(root,lam) in dict(rule=(2/(d+1),r/(d+1)),scalar=point(b0),full=point(b)).items():
        coef=lam*design(root);w=np.r_[T@coef,coef]
        change,rec=score(test,w,cen,s=1.5*n/(64 if d==2 else 54))
        v,f,q=test;F=f@w
        cost=((q@w)*w).sum(-1)
        quad=-2*(leave(v*F)-leave(v)*leave(F))-leave(cost)
        ans[k]=dict(root=root,strength=lam,validation=err(quad),**rec)
        D[k]=(quad,change)
    for k in ('scalar','rule'):
        ans[k].update(quadVsFull=err(D[k][0]-D['full'][0]),gainVsFull=err(D[k][1]-D['full'][1]))
    ans['scalar']['gainVsRule']=err(D['scalar'][1]-D['rule'][1])
    print(tag,'score, reweighted, ESS',[(k,round(float(a['validation'][0]),3),round(float(a['gain'][0]),3),round(float(a['ess']),2)) for k,a in ans.items()],flush=True)
    dump('validate'+tag,ans)
if __name__=='__main__':
    for a in sys.argv[1:]:
        k,r=a.split(':');test(k,int(r))
