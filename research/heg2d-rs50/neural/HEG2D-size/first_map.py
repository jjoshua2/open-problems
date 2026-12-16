# SPDX-License-Identifier: Apache-2.0
"""Push each changed determinant through the same 16-step outer flow."""
from first_score import *
import adjust_plan as ap, cell_bank as cb
from adjust_ablate import vectors
def point(x,r):
    f,g,J,ld=ap.jet(x,False,r)
    v=cb.vector(r,16,'old')[:10]
    return f,g,J,ld,f[:,64:74]@v,g[:,:,64:74]@v
def mapped(name,tags=tags):
    r,x,guide,rates,offset=source(name)
    length=L*r/50
    Z=np.load(folder/(name+'_native.npz'))
    G=np.load('.first/'+name+'.npz')
    plan=ap.read('plan')['arms']
    scalar,mu=vectors()
    def co(k):
        if k=='scalar':
            v=scalar['shape_solo']
            return ap.adapt(v,False,r),mu@v*np.sqrt(r/50)
        k={'wide':'eb','wide_dual':'eb_dual','dual':'shape_dual','resid':'dual'}.get(k,k)
        return ap.adapt(plan[k]['b'],False,r),plan[k]['offset']*np.sqrt(r/50)
    extra=['shape','dual','resid','wide','wide_dual','scalar']
    B,C=zip(*map(co,extra))
    B=np.stack(B,1)
    a=1e6/(52*length**2)
    def dot(u,v):return np.sum(u*v,axis=1)
    ref=x[::80][:8]
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+scales[:,None,None,None]*(ref-.5)).reshape(-1,26,2)
    _,_,_,ld,A,_=point(z,r)
    P={}
    for k in tags:
        w=(2*logs(z,at(k,r))+ld+2*A).reshape(-1,8)
        P[k]=(w[1:]-w[:1]+52*np.log(scales[1:,None])).max()
    P.update({k:P['ref']+4 for k in extra})
    out={k:np.zeros((len(x),2)) for k in P}
    grads={k:G[k] for k in tags}
    data={k:Z[k].reshape(-1,2) for k in tags}
    z,t=cb.group(x[:5],grads["ref"][:5],data["ref"][:5,1],-.5*data["ref"][:5,0],False,r,[16])
    reference=cb.cost(t[0][0],z,t[0][1],t[0][2],cb.vector(r,16,"old"))
    for i in range(0,len(x),32):
        sl=slice(i,i+32)
        y=x[sl].copy()
        f,g,J,ld,A,h=point(y,r)
        inv=np.linalg.inv(J.transpose(0,2,1))
        v={key:val[sl].copy() for key,val in grads.items()}
        div={k:np.zeros(len(y)) for k in tags}
        V=cb.ewald(y,False)
        for j in range(16):
            for k in tags:
                D,H,T=cb.tensor(False)(y,v[k])
                if k=='ref':
                    M=np.eye(52)+H/8
                    Minv=np.linalg.inv(M)
                div[k]-=np.einsum('nij,nij->n',Minv,T)/8
                v[k]=cb.mul(M,v[k])
            y+=D.reshape(y.shape)/8
        potential=1e6*(cb.ewald(y,False)-V)/(26*length)
        for k in tags:
            u=grads[k][sl]
            vv=cb.mul(inv,u+h)
            z,e=data[k][sl].T
            out[k][sl,0]=z+ld+2*A
            out[k][sl,1]=e+potential+a*(div[k]-dot(u,u)-2*dot(u,h)+dot(vv,vv))
        if i==0:np.testing.assert_allclose(out["ref"][:5],reference,atol=1.e-7,rtol=0)
        u=grads['ref'][sl]
        vv=cb.mul(inv,u+h)
        amp,slope=ap.cap(f@B-C)
        grad=(g@B)*slope[:,None,:]
        d=inv@grad
        de=a*(dot(d,2*vv[:,:,None]+d)-2*dot(u[:,:,None],grad))
        for j,k in enumerate(extra):
            out[k][sl]=out['ref'][sl]+np.stack([2*amp[:,j],de[:,j]],1)
    np.savez_compressed(folder/(name+'_map.npz'),**{k:v.reshape(24,80,2) for k,v in out.items()},pressure=list(P.values()))
if __name__=='__main__':
    for k in sys.argv[1:]:
        mapped(k)
        report(k,'map')
