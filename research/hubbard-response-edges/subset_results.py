"""NumPy-only replay of the three-action screen on 1613, with exact conditional tests on 933."""
from pathlib import Path
import numpy as np
from subset import REF,design,draw,vectors,coeff,save,contrast,POLY,TASKS,source,conditional_var

def report(o,p,keep,values,seed):
    X=o.shape[:2]
    v=vectors(o)[0].reshape(-1,8)
    a,b,pr,ix=design(v,'single','three',3,.5,True)
    np.testing.assert_allclose(p,pr,atol=1.e-13,rtol=1.e-12)
    assert np.array_equal(keep,draw(p,np.random.default_rng(2613).random(len(v))))
    assert (keep.sum(1)==3).all() and keep[ix].all()
    assert len(values)==len(v)*3 and np.isfinite(values).all()
    e=np.zeros_like(v);e[keep]=values
    base=.5*(REF[32]+e[ix])[:,None]
    ht=base+keep*(e-base)/p
    mat={}
    for tag in ['single','two','three','eight']:
        w=coeff(v,tag)
        norm=w.sum(-1)
        assert (norm>=0).all()
        mat[tag]=np.stack([(w*ht).sum(-1),norm],-1).reshape(*X,2)
    results=[]
    for a,b in [('single','three'),('single','two'),('two','three')]:
        p0,t=mat[a],mat[b]
        def val(r):return r[...,0].sum()/r[...,1].sum()
        def gain(x,y):return contrast((1,x),(-1,y))[0]
        g,se,worst=contrast((1,p0),(-1,t))
        small=-contrast((-1,p0),(1,t))[2]
        h=len(t)//2
        C=t[...,1]
        z=dict(seed=seed,parent=a,trial=b,sampled_parent=val(p0),sampled_trial=val(t),gain=g,se=se,
               early=gain(p0[:h],t[:h]),late=gain(p0[h:],t[h:]),min_delete=small,max_delete=worst,
               weight_fraction=C.mean()**2/(C**2).mean())
        results.append(z)
        print(seed,a,b,*(round(z[s]*1e6,2) for s in ('gain','se','early','late','min_delete','max_delete')),
              'weight fraction',round(z['weight_fraction'],4))
    return results

def exact():
    out=[]
    for ly,parent,trial in TASKS:
        o=source(ly,933)
        v=vectors(o)[0].reshape(-1,8)
        e=o[...,2].reshape(-1,8)
        a,b,p,ix=design(v,parent,trial,3,.5,True)
        r=(REF[ly]+e[ix])[:,None]*.5
        variances=[]
        for tag,C in [(parent,a),(trial,b)]:
            poly=POLY[tag]
            act=lambda z:sum(k*np.roll(z,-j,-1) for j,k in enumerate(poly))
            np.testing.assert_allclose(C.sum(-1),(act(v)**2).sum(-1),atol=5.e-13)
            np.testing.assert_allclose((C*e).sum(-1),(act(v)*act(v*e)).sum(-1),atol=5.e-13)
            w=C*(e-r)
            # Integrate each endpoint numerator over every nonempty interval.
            knots=(-p.cumsum(1)[:,:-1])%1
            z=np.concatenate([np.zeros((len(p),1)),np.sort(knots,axis=1),np.ones((len(p),1))],axis=1)
            total=np.zeros(len(p))
            for l,h in zip(z.T,z.T[1:]):
                u=np.where(h-l>1.e-13,(l+h)*.5,.314159)
                keep=draw(p,u)
                assert (keep.sum(1)==3).all() and keep[ix].all()
                total+=(h-l)*(C*(r+keep*(e-r)/p)).sum(-1)
            err=max(abs(total-(C*e).sum(-1)))
            assert err<1.e-11
            out.append(dict(ly=ly,parent=parent,trial=trial,term=tag,orbits=len(p),max_numerator_err=err))
    save('subset_exact.csv',out)
    print('Conditional checks',sum(r['orbits'] for r in out),'max error',max(r['max_numerator_err'] for r in out))

if __name__=='__main__':
    exact()
    o=source(32,933)
    v=vectors(o)[0].reshape(-1,8)
    _,_,p,ix=design(v,'single','three',3,.5,True)
    keep=draw(p,np.random.default_rng(2613).random(len(v)))
    out=report(o,p,keep,o[...,2].reshape(-1,8)[keep],933)
    if Path('subset1613.npz').exists():
        z=np.load('subset1613.npz')
        signs=z['logsign']
        assert signs.shape==(32,20,8,2) and np.all(abs(signs[...,1])==1)
        assert abs(signs[...,0,0]-z['ll']).max()<1.e-7
        assert np.all((z['X']&1).sum(-1)==84) and np.all((z['X']>>1).sum(-1)==84)
        o=np.concatenate([signs,np.zeros_like(signs[...,:1])],-1)
        out.extend(report(o,z['p'],z['keep'],z['e'],1613))
    save('subset_results.csv',out)
