"""Energy fit to the thirteen already contracted channels. No additional hopping calls."""
import sys,json
from pathlib import Path
import numpy as np
from parts_draw import source
from bridge_stats import STRIPES,weights,window,factor
from joint import kernel,cost,contrast,local
from analyze import save,paired,vectors
from pack_inverse import BETA,GAMMA

def terms(o,F,shifts,c0):
    a=vectors(o)[0];b=a*o[...,3]
    A=window(a,shifts)
    B=window(b,shifts)
    W=np.stack([window(b*f,shifts) for f in np.moveaxis(F,-1,0)],-1)
    err=np.max(abs(c0*B+W.sum(-1)-A)/(1+abs(A)))
    assert err<1.e-7
    return A,B,W,err

def scale(A,B,W,mass):
    def avg(M):return np.einsum('ijk,ijkl->l',mass*B,M,optimize=True)
    mu=avg(W)/(mass*B**2).sum()
    u=W-B[...,None]*mu
    den=(mass*A**2).sum()
    sd=np.sqrt(np.einsum('ijk,ijkl,ijkl->l',np.broadcast_to(mass,A.shape),u,u,optimize=True)/den)
    assert np.min(sd)>1.e-8
    return np.stack([mu,sd])

def features(A,B,W,spec):
    mu,sd=np.asarray(spec)
    u=(W-B[...,None]*mu)/sd
    h=A[...,None]
    z=np.sign(h)*u/np.hypot(h,u)
    r=2*(1-B/A)
    q=(r/(1+r*r))[...,None]
    v=q*r[...,None]
    return np.concatenate([q,v,z,2*z*q,z*v],-1)

def load(n,tag,spec=None):
    _,o,r,m=source(n,tag)
    with np.load(f'parts_{tag}{n}.npz') as p:
        F=p['F'];c0=float(p['c0'])
    w=STRIPES['eight' if n==16 else 'three']
    x,y=o[:80],o[80:]
    K=kernel(x,y,r,m,n,w)
    R=weights(x)
    A,B,W,err=terms(o,F,w,c0)
    if spec is None:
        assert tag=='bridge'
        spec=scale(A[:80],B[:80],W[:80],R)
    f=features(A,B,W,spec)
    prev=f[...,:2]@[BETA,GAMMA]
    np.testing.assert_allclose(prev+1,factor(o,w,BETA,GAMMA),atol=1.e-12)
    assert np.max(abs(f))<=1+1.e-12 and np.isfinite(f).all()
    print(n,tag,'max scaled projection error',err)
    return (K,R,f[:80],f[80:]),spec

def system(d):
    K,R,b,y=d
    w,e,_,j,q=K
    w=w*R
    s=w*(e-(e*w).sum()/w.sum())
    def quadratic(a,v):
        a=a.reshape(-1,a.shape[-1])
        return a.T@(v.reshape(-1,1)*a)/w.sum()
    g=np.einsum('...a,...->a',b,s,optimize=True)/w.sum()
    A=quadratic(b,s)+quadratic(b[j]-y,.5*(q+abs(q))*R[j])
    return A,g

def fit(sets):
    pairs=[system(d) for d in sets]
    A,g=[np.mean(v,axis=0) for v in zip(*pairs)]
    A+=.01*np.eye(len(g))
    assert np.linalg.eigvalsh(A)[0]>0
    result={'pooled':[BETA,GAMMA]}
    for name,N in [('refit',2),('linear',15),('product',41)]:
        c=-np.linalg.solve(A[:N,:N],g[:N])
        norm=abs(c).sum()
        print(name,'unscaled L1',norm)
        c=c/max(norm/.14,1.)
        result[name]=c.tolist()
    return result

def study(n,tag,data,coefs):
    K,R,b,y=data
    base=local(K,n,0.)*R
    def apply(c):
        return cost(K,1+b[...,:len(c)]@c,1+y[...,:len(c)]@c)*R
    acts={name:apply(c) for name,c in coefs.items()}
    for name,t in acts.items():
        row=dict(ly=n,group=tag,kind=name,**paired(np.concatenate([base[...,:2],t],-1)))
        for other,z in acts.items():
            d,se,worst=contrast((1,t),(-1,z))
            row['vs_'+other]=-d;row['vs_'+other+'_se']=se;row['vs_'+other+'_min']=-worst
        row['passes']=row['vs_pooled']>3*row['vs_pooled_se'] and row['unsigned_delta']<0
        print(n,tag,name,'raw, over pooled, absolute-cost gains (millionths)',
                np.round(1.e6*np.array([-row['delta'],row['delta_se'],row['vs_pooled'],row['vs_pooled_se'],
                    -row['unsigned_delta'],row['unsigned_se']]),2))
        yield row

def run(mode):
    path=Path('parts_coeff.json')
    sets={}
    if mode=='fit':
        spec={}
        for n in (16,32):
            sets[n,'bridge'],s=load(n,'bridge')
            spec[str(n)]=s.tolist()
        coefs=fit(sets.values())
        if not path.exists():path.write_text(json.dumps(dict(spec=spec,coefs=coefs),indent=2)+'\n')
        lock=json.loads(path.read_text())
        for name,block in [('spec',spec),('coefs',coefs)]:
            for k,v in block.items():np.testing.assert_allclose(v,lock[name][k],rtol=2.e-8,atol=1.e-9)
        coefs=lock['coefs']
    elif mode=='test':
        lock=json.loads(path.read_text())
        coefs=lock['coefs']
        for n,tag in [(16,'rep'),(16,'newenv'),(32,'newenv')]:
            sets[n,tag],_=load(n,tag,lock['spec'][str(n)])
    else:raise ValueError('use fit or test')
    rows=[r for (n,tag),d in sets.items() for r in study(n,tag,d,coefs)]
    if mode=='test':
        gate=[bool(r['passes']) for r in rows if r['kind']=='product']
        assert len(gate)==3
        print('product test',gate,all(gate))
    save('parts_'+mode+'.csv',rows)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run(sys.argv[1])
