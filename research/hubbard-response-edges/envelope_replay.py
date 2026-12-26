"""Reused samples outside the bridge. Direct results are support-sensitive diagnostics only."""
import numpy as np
from envelope import Point,rules,coefficients,estimator
from direct_stats import parts,ingredients,evaluate
from step_curve import basis
from analyze import paired,save
from joint import data,contrast

def run(ly,source,seed):
    w=np.ones(8) if ly==16 else np.sqrt([1.,2.,1.])
    if source=='direct':
        d=parts(ly)
        a,b,j,m=(d[k] for k in ['x','y','rows','m'])
        np.testing.assert_allclose(w,d['w'])
    else:
        a,b,j,m=data(ly,seed)
    x=Point(a,w,source);y=Point(b,w,source)
    c=coefficients()
    def pair(rule):return x.response(rule,ly,c),y.response(rule,ly,c)
    raw=estimator(x,y,j,m,6*ly,*pair('raw'),.5)
    z=pair('mixed')
    if source=='direct':
        args=ingredients(ly,d)
        old=evaluate(args,1+basis(args[0],ly)@c,1+basis(args[1],ly)@c)
        new=estimator(x,y,j,m,6*ly,*z,0.)
        np.testing.assert_allclose(new,old[...,2:],atol=1.e-10)
    for lam in (.5,1.,.1):
        ref=estimator(x,y,j,m,6*ly,*z,lam)
        for rule in ['mixed','half','absolute']:
            dx,dy=pair(rule)
            trial=estimator(x,y,j,m,6*ly,dx,dy,lam)
            info=paired(np.concatenate([raw[...,:2],trial],-1))
            h,se,worst=contrast((1,trial),(-1,ref))
            r=dict(ly=ly,source=source,seed=str(seed),aux=lam,rule=rule,
                   rows_flipped=int((((x.A+dx)*x.A<0).any(-1)).sum()),
                   max_weight_share=trial[...,1].max()/trial[...,1].sum(),
                   vs_mixed=h,vs_mixed_se=se,worst_vs_mixed=worst,**info)
            if rule=='half' and lam==.5:
                print(ly,source,seed,r['rows_flipped'],'gain, vs mixed in millionths, weight and edge share',
                      np.round(np.array([-1.e6*r['delta'],1.e6*r['delta_se'],-1.e6*h,1.e6*se,
                      r['max_weight_share'],info['max_abs_edge_share']]),5),flush=True)
            yield r
if __name__=='__main__':
    out=[]
    for ly in [16,32]:
        seeds=(735,791,933,1619 if ly==16 else 1613)
        for s in [*seeds,seeds]:out.extend(run(ly,'mixture',s))
        out.extend(run(ly,'direct','all'))
    save('envelope_replay.csv',out)
