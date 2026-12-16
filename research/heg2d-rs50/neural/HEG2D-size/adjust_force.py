# SPDX-License-Identifier: Apache-2.0
"""Energy-free residual calibration and a diagnostic cross-fit."""
from adjust_law import *
from adjust_score import safety
def calibrate(z,F,H,r):
    w=weights(z)
    K=full(w@H)
    mu=w@F
    U,C,f=law(K,r)
    opts=list(changes(K,r))
    b=np.stack([v for v,_ in opts]+[-U@f])
    return b,b@mu
def makeforce(name):
    tri,r,*_=spec(name)
    Z,F,L,H,P=bank(name)
    z=Z[:,:,0].ravel()
    # Contiguous halves retain both kinds of starts, with no shared chains.
    first=np.repeat(np.arange(24)<12,80)
    y=np.zeros((2,4,len(z),3))
    for fit,hold,idx in [(slice(None),slice(None),0),(first,~first,1),(~first,first,1)]:
        b,c=calibrate(z[fit],F[fit],H[fit],r)
        quad=b[:,ii]*b[:,jj]*np.where(ii==jj,1.,2.)
        y[idx][:,hold]=np.stack([(F[hold]@b.T-c).T,(L[hold]@b.T).T,(H[hold]@quad.T).T],axis=2)
    np.savez_compressed(root/(name+'_force.npz'),y=y)
def force(name):
    tri,r,*_=spec(name)
    t=dict(np.load(root/(name+'_pack.npz')))
    U,C,f=law(t['K'],r)
    d=t['d']@U/2
    se=err(t['djk']@U)/2
    pred=[p for b,p in changes(t['K'],r)]
    Z=ref(name)
    ok=bool(safety(name)['ok'] and t['P'][:,0].max()+4<0 and cs.describe(Z)['ok'])
    a={}
    for key,y in zip(['target','cross'],np.load(root/(name+'_force.npz'))['y']):
        u,l,q=np.moveaxis(y,-1,0)
        v,g=cap(u)
        Q=Z[None]+np.stack([2*v,g*(l+g*q)],-1).reshape(4,*Z.shape)
        tags=['one','two','three','separate']
        def diff(x,y):return cs.compare([x,y],{0:1,1:-1},ok)
        a[key]=dict(arms={k:cs.describe(v) for k,v in zip(tags,Q)},
                    gains={k:diff(Z,v) for k,v in zip(tags,Q)},third=diff(Q[1],Q[2]),joint=diff(Q[3],Q[2]))
    return dict(base_ok=ok,correlation=C,predicted=f,observed=d,se=se,price=pred,**a)
def show(k,a):
    print(k,'derivatives',np.round(a['observed'],3),np.round(a['se'],3),flush=True)
    for m in ['target','cross']:
        t=a[m]
        print(m,*[str(np.round(v['value'],3))+('' if v['admit'] else '*') for v in [*t['gains'].values(),t['third'],t['joint']]],flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:
        makeforce(k)
        a=force(k)
        save(root/(k+'_force.json'),a)
        show(k,a)
