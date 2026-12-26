"""Joint energy screens. All contrasts are candidate minus comparison in t/site."""
import sys
import numpy as np
from analyze import vectors,save,measure,paired
from pathlib import Path

STATES={'one':(0,), 'two':(0,1), 'even':(0,2,4,6), 'eight':tuple(range(8))}
REF={16:-.760047,32:-.758635}

def data(ly,seed):
    if isinstance(seed,tuple):
        return tuple(np.concatenate(v,axis=1) for v in zip(*(data(ly,s) for s in seed)))
    if seed not in (735,791,701):
        with np.load(f'{ly}_{seed}_fresh.npz') as d:
            return tuple(d[k] for k in ('x','y','rows','m'))
    k=f'{ly}_{seed}_'
    z=np.load('runs.npz')
    if ly==32 and seed!=701:
        x=np.load('translations.npz')[k[:-1]]
        y=np.load('joint-edges.npz')[k+'y']
        assert np.array_equal(y[...,0,:],z[k+'edge_o'][...,0,:])
        assert np.array_equal(x[...,0,:],z[k+'o'][...,0,:])
    else:
        y=z[k+'edge_o']
        x=z[k+'o'][...,:y.shape[-2],:]
    return x,y,z[k+'edge_rows'],z[k+'edge_m']

def project(o,shifts):
    v,n=vectors(o)
    h=v*o[...,2]
    def summation(v):
        if isinstance(shifts,dict):
            return sum(c*np.roll(v,-j,axis=-1) for j,c in shifts.items())
        return sum(np.roll(v,-j,axis=-1) for j in shifts)
    a,b=summation(v),summation(h)
    assert (a!=0).all()
    return a,b,n

def kernel(x,y,rows,m,ly,shifts,balance='individual'):
    # All cyclic origins of one group of stripe positions. Fermion parities
    # are already included in both x and y. H_xy has the original hop sign.
    a,b,n=project(x,shifts)
    c,d,t=project(y,shifts)
    j=(rows,np.arange(x.shape[1]))
    stride=len(x)//len(y)
    assert len(y)*stride==len(x)
    def overlap(u):
        r=np.exp(-abs(u))
        return r/(1+r*r)
    if balance=='individual':
        r=overlap((n+np.log(abs(a)))[j]-(t+np.log(abs(c))))
        q=a[j]**2*np.sign(a[j]*c)*r
    elif balance=='mixture':
        q=a[j]*c*overlap(n[j]-t)
    elif balance=='degree':
        # In this mode m includes the degree at the other endpoint in column 5.
        u,v=m[...,0,None],m[...,5,None]
        q=a[j]*c*np.sqrt(v/u)*overlap(n[j]-t+.5*np.log(v/u))
    else: raise ValueError(balance)
    return (a*a,b/a,d/c,j,q*(stride*m[...,0]*m[...,1]/(6*ly))[...,None])

def cost(kernel,f,fy):
    w,e,_,j,q=kernel
    z=q*(f[j]-fy)**2
    signed=np.zeros(w.shape[:-1])
    unsigned=signed.copy()
    signed[j]=z.sum(-1)
    unsigned[j]=abs(z).sum(-1)
    weight=w*f**2
    return np.stack([(weight*e).sum(-1)+signed,weight.sum(-1),unsigned,signed],-1)

def local(k,ly,alpha,tau=1.5,center=None):
    _,e,ey,_,_=k
    if center is None:center=REF[ly]
    def f(e):return 1-alpha*np.tanh((e-center)*(6*ly)/tau)
    return cost(k,f(e),f(ey))

def contrast(*terms):
    # Correlated linear combinations of ratios, retaining chain dependence.
    a=np.stack([t.sum(0) for c,t in terms],1)
    assert np.isfinite(a).all()
    w=np.array([c for c,t in terms])
    def est(z):
        return z[...,0]/z[...,1]@w
    total=a.sum(0)
    jk=est(total-a)
    return est(total),np.sqrt(len(a)-1)*jk.std(),jk.max()

def diff(base,candidate):
    d,se,worst=contrast((-1,base),(1,candidate))
    return dict(delta=d,se=se,worst_delete=worst)

def evaluate(ly,label,series,balance,alphas):
    x,y,rows,m=series
    K={s:kernel(x,y,rows,m,ly,v,balance) for s,v in STATES.items()}
    baseline='eight' if ly==16 else 'one'
    b={s:local(k,ly,0) for s,k in K.items()}
    out=[]
    for a in alphas:
        v={s:local(k,ly,a) for s,k in K.items()}
        for s in STATES:
            comp=v[s]
            ans=paired(np.concatenate((b[baseline][...,:2],comp),-1))
            row=dict(ly=ly,seed=label,estimator=balance,state=s,alpha=a,**ans)
            for name,z in [('shift',diff(b[baseline],b[s])),('own',diff(b[s],comp)),
                           ('vs_filtered_host',diff(v[baseline],comp)),('vs_two',diff(v['two'],comp))]:
                row[name]=z['delta']
                row[name+'_se']=z['se']
            dd,se,_=contrast((1,comp),(-1,b[s]),(-1,v[baseline]),(1,b[baseline]))
            row.update(interaction=dd,interaction_se=se)
            out.append(row)
            if balance=='individual':
                print(ly,label,s,a,*[round(1.e6*row[q],1) for q in
                  ('delta','delta_se','own','own_se','vs_filtered_host','vs_filtered_host_se','interaction','interaction_se','unsigned_delta','unsigned_se')])
    return out

def validate():
    z=np.load('runs.npz')
    for ly in (16,32):
        for seed in (735,791):
            x,y,r,m=data(ly,seed)
            if ly==32:x=x[...,:1,:];y=y[...,:1,:]
            k=kernel(x,y,r,m,ly,range(x.shape[2]))
            for alpha in (.06,.12):
                orig=measure(z,f'{ly}_{seed}',ly,alpha,'local')
                a=np.concatenate([local(k,ly,0)[...,:2],local(k,ly,alpha)],-1)
                # Full sums repeat each origin, scaling all six columns equally.
                np.testing.assert_allclose(a/x.shape[2],orig,rtol=1.e-10,atol=1.e-12)

if __name__=='__main__':
    out=[]
    print('Ly seed state a | vs PR [SE] | filter at fixed state [SE] | vs filtered PR [SE] | interaction [SE] | unsigned vs PR [SE] (millionths)')
    for ly in (16,32):
        if len(sys.argv)>1 and str(ly) not in sys.argv[1:]:continue
        for seed in [735,791,(735,791),933]:
            if seed==933 and not Path(f'{ly}_933_fresh.npz').exists():continue
            dataset=data(ly,seed)
            for est in ('individual','mixture'):
                out.extend(evaluate(ly,'reused' if isinstance(seed,tuple) else seed,dataset,est,[.06,.12]))
    if len(sys.argv)==1:
        validate()
        save('joint.csv',out)
