# SPDX-License-Identifier: Apache-2.0
"""Retain all draws. Locate high-influence configurations and check short-distance behavior."""
import sys
import numpy as np
from base21 import N,RS,L,Parent,OUT,bank,compact,read,eq,sha,ratio_rows,enrich,q,K

LEFT,RIGHT=np.triu_indices(N,1)


def minimum(x):
    v=x[...,LEFT,:]-x[...,RIGHT,:]
    v-=L*np.rint(v/L)
    return np.sqrt(np.einsum('...i,...i->...',v,v).min(-1))


def investigate(key,states):
    x,y,d=bank(key)
    state=states[d['cfg']['phase']]
    assert d['cfg']['ids']==state.ids
    w,e,T,B,Q=y[:,:,:5].transpose(2,0,1)
    m=len(x)
    r=np.vstack([minimum(v) for v in x])
    ef=w/w.mean()*(e-np.average(e,weights=w))
    z=abs(ef).reshape(-1)
    top=np.argsort(z)[::-1][:8]
    indices=np.unique(np.r_[top,np.argmin(r),np.argmax(Q),np.argmax(abs(w*B))])
    pts=x.reshape(-1,N,2)[indices]
    def cross(s):
        a,ev,t=s.evaluate(pts)
        return np.stack([ev,t,q(a)/N,a[:,0],a[:,1]],1)
    other={k:cross(s) for k,s in states.items()}
    eq(other[state.key][:,0],e.reshape(-1)[indices],.0001)
    groups=np.digitize(r,[.3,.5,.7,.9,1.1])
    obs={}
    for i in range(6):
        mask=groups==i
        obs['mass'+str(i)]=ratio_rows(mask,w)
        obs['shift'+str(i)]=ratio_rows(mask*(e+32062),w)
        obs['balance'+str(i)]=ratio_rows(mask*B,w)
    stats=enrich(obs,{h:{h:1} for h in obs},d['seconds'])
    stats.pop('sums')
    top1=np.unravel_index(top[0],e.shape)
    extra=dict(row=top1,energy=e[top1],rmin=r[top1],grad2=Q[top1],influence=ef[top1],
               varianceShare=z[top[0]]**2/(z@z),chain=d['motion']['chainIDs'][top1[0]])
    print(key,'largest',extra,flush=True)
    return dict(source=d['bank'],strata=stats,largest=extra,indices=indices,rmin=r.ravel()[indices],
                control=other,rawCount=np.bincount(groups.ravel(),minlength=6),
                signedInfluence=ef.ravel()[indices],rawWeight=w.ravel()[indices],
                rminQuantiles=np.quantile(r,[0,.0001,.001,.01,.1,.5,.9,1]))


def squeeze(s,x):
    # All trials use the polarized cusp. Test psi(r)/r, not psi(r), along
    # the nearest-pair axis. Divide out the linear zero in the actual state.
    delta=x[:,RIGHT]-x[:,LEFT]
    delta-=L*np.rint(delta/L)
    ids=(delta**2).sum(2).argmin(1)
    i=np.arange(len(x))
    u=delta[i,ids]
    c=x[i,LEFT[ids]]+.5*u
    dr=u/np.linalg.norm(u,axis=1,keepdims=True)
    lengths=np.array([.9,.65,.5,.4,.3,.2,.1,.05,.025,.0125,.00625,.003125,.0015625,
                      .00078125,.000390625,.0001953125])
    vals=[]
    for r in lengths:
        y=x.copy()
        y[i,LEFT[ids]]=c-.5*r*dr
        y[i,RIGHT[ids]]=c+.5*r*dr
        a,e,t=s.evaluate(y)
        vals.append(np.stack([a[:,0]-np.log(r),a[:,1],e,t],axis=1))
    v=np.asarray(vals)
    ell=v[:,:,0]
    slopes=np.diff(ell,axis=0)/np.diff(lengths)[:,None]
    limit=2*slopes[-1]-slopes[-2]
    ratio=ell-ell[:1]+np.log(lengths/lengths[0])[:,None]
    print(s.key,'polarized slopes',np.quantile(limit,[0,.5,1]),
          'largest log amplification',np.max(ratio[1:]),flush=True)
    return dict(lengths=lengths,slopes=slopes[-3:],limitingSlope=limit,ratio=ratio,
                energyQuantiles=np.quantile(v[:,:,2],[0,.05,.5,.95,1],axis=1),
                changes=(v[:,:,1]!=v[0,:,1]).sum(1),id=s.ids)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ids=sys.argv[2:]
    states={k:Parent(k) for k in ids}
    jobs={}
    for p in ids:
        for g in (0,1):
            key=f'parent{6-g}' if p=='rounds' else p+'draw'+str(g)
            jobs[key]=investigate(key,states)
    x=bank('parent2')[0][:,9]
    compact(OUT/(sys.argv[1]+'.json'),dict(jobs=jobs,squeeze={k:squeeze(s,x) for k,s in states.items()}))
