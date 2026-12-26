"""How much of the full correction survives only acting on stripe cancellations?"""
import numpy as np
from envelope import Point,estimator,coefficients,read
from envelope_fresh import read as last
from bridge_stats import factor,STRIPES
from pack_inverse import BETA,GAMMA
from joint import contrast
from analyze import save

def extra(x,raw):
    ix=(np.arange(raw.shape[-2])[:,None]+np.arange(len(x.w)))%raw.shape[-2]
    B=(x.a*raw[...,3][...,ix]).sum(-1)
    def cheap(S):
        r=np.divide(2*(x.A-B),S,out=np.zeros_like(S),where=S>0.)
        return (BETA*S*r+GAMMA*x.A*r*r)/(1+r*r)
    pooled,relaxed=cheap(abs(x.A)),cheap(.5*(abs(x.A)+x.ab))
    key='eight' if len(x.w)==8 else 'three'
    exp=x.A*(factor(raw,STRIPES[key],BETA,GAMMA)-1)
    np.testing.assert_allclose(pooled,exp,atol=1e-13)
    return pooled,relaxed

def mask(x,p):
    return abs(x.A)<p*x.ab

def rates(x,D,t,u,r,m):
    # Expected fraction on the trial and among all its legal hop targets.
    w=(x.A+D)**2
    state=np.stack([(w*t).sum(-1),w.sum(-1)],-1)
    j=r,np.arange(r.shape[1])
    hop=w[j]*m[...,0,None]
    nbr=np.stack([(hop*u).sum(-1),hop.sum(-1)],-1)
    return state,nbr

def evaluate(n,group):
    a,b,r,m=last(n) if group=='newenv' else read(n,group=='rep')
    w=np.ones(8) if n==16 else np.sqrt([1,2,1])
    x,y=Point(a,w),Point(b,w)
    c=coefficients()
    steps=[(o.response('half',n,c),*extra(o,v)) for o,v in [(x,a),(y,b)]]
    def pair(kind,p):
        ts=[mask(o,p) for o in [x,y]]
        def increment(F,Q,R,t):
            if kind=='raw':return np.zeros_like(F)
            if kind=='pooled':return Q
            if kind=='relaxed':return R
            if kind=='full':return F
            if kind=='sparse':return F*t
            if kind=='hybrid':return np.where(t,F,Q)
            raise KeyError(kind)
        return [increment(*s,t) for s,t in zip(steps,ts)],ts
    for lam in (.5,.1,1.):
        def estimate(D):return estimator(x,y,r,m,6*n,*D,lam)
        raw=estimate(pair('raw',0)[0])
        pooled=estimate(pair('pooled',0)[0])
        full=estimate(pair('full',2)[0])
        for kind,ps in [('pooled',[0]),('relaxed',[0]),('full',[2]),
                        ('sparse',[1/3,1/6,.5,2/3,1]),('hybrid',[1/3,1/6,.5,2/3,1])]:
            for p in ps:
                D,(t,u)=pair(kind,p)
                z=estimate(D)
                state,nbr=rates(x,D[0],t,u,r,m)
                row=dict(ly=n,group=group,aux=lam,kind=kind,p=p,
                         state_hits=int(t.any(-1).sum()),edge_hits=int(u.any(-1).sum()))
                for tag,v in [('state',state),('neighbor',nbr)]:
                    v0,se,_=contrast((1,v))
                    row[tag]=v0;row[tag+'_se']=se
                for tag,v in [('raw',raw),('pooled',pooled),('full',full)]:
                    d,se,worst=contrast((1,z),(-1,v))
                    row[tag+'_gain']=-d;row[tag+'_se']=se;row[tag+'_min']=-worst
                row['retained']=row['raw_gain']/contrast((1,raw),(-1,full))[0]
                row['edge_share']=z[...,2].max()/max(z[...,2].sum(),1.e-50)
                row['gate']=(row['pooled_gain']>3*row['pooled_se'] and row['neighbor']<.05)
                if lam==.5 and (p==1/3 or kind in ('pooled','relaxed','full')):
                    print(n,group,kind,'state and neighbor %, raw and pooled gains/SE, retained %',
                        np.round([100*row['state'],100*row['neighbor'],
                         *[row[k]*1.e6 for k in ('raw_gain','raw_se','pooled_gain','pooled_se')],
                         row['retained']*100],3))
                assert np.isfinite(list(v for v in row.values() if not isinstance(v,str))).all()
                yield row

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    groups=[(16,'bridge'),(16,'rep'),(32,'bridge'),(16,'newenv'),(32,'newenv')]
    rows=[r for g in groups for r in evaluate(*g)]
    gate=[r['gate'] for r in rows if r['kind']=='sparse' and r['p']==1/3 and r['aux']==.5 and r['group']=='newenv']
    assert len(rows)==195 and len(gate)==2
    print('prespecified practical test',gate,all(gate))
    save('sparse_step.csv',rows)
