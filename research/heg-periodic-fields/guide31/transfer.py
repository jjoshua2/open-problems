"""Linear smoothing across densities, preserving signed nodes and projected momentum."""
import sys
import resource
import time
from pathlib import Path
import numpy as np
from densities import Basis
from plane import data, out
from initial import label
from report31 import load_arm, tag, archived
from stats31 import summarize, ratio_rows, write, read, pool

K=5.e5/(31**2*128)
EPS=2.e-8


def vectors(p,n=128,r=31):
    """Order A-D and within-density averaging policy are the same in both families."""
    assert n in (64,128) and r in range(30,34)
    d=data(label(p,n,r,"D"))
    ref=data(label(p,n,r,"Smooth"))
    assert d['params']==ref['params']
    for attr in ("ceiling","inverseWidth","n","rs","spin"):
        assert d.get(attr)==ref.get(attr)
    assert d['names']==ref['names'] and d['basis']==ref['basis']
    rows=[]
    a=np.arange(30,34)
    for j in a:
        x=data(label(p,n,int(j),"Smooth"))
        assert x["n"]==n and x["rs"]==j and x["spin"]==d["spin"]
        assert x["basis"]==d["basis"] and x["names"]==d["names"]
        assert x["train"]==[label(p,n,int(j),"T")+t for t in ("10","11")]
        rows.append(np.array(x["w"])*np.sqrt(r/j))
    X=np.stack((np.ones(4),a-r),1)
    h=(np.linalg.inv(X.T@X)@X.T)[0]
    leverage=h[r-30]
    leave=h.copy()
    leave[r-30]=0
    leave/=1-leverage
    np.testing.assert_allclose([h@X,leave@X],[[1,0],[1,0]],atol=1.e-12)
    masked=leave@rows
    smooth=np.array(ref["w"])
    full=h@rows
    np.testing.assert_allclose(full,smooth+(1-leverage)*(masked-smooth),rtol=0,atol=1e-11)
    if r==31:
        np.testing.assert_allclose(h,np.array([4,3,2,1])/10)
        np.testing.assert_allclose(leave,np.array([4,0,2,1])/7)
    return d,np.stack([smooth-d["w"],masked-smooth]),1-leverage


def models():
    for p in "GC":
        d,delta,alpha=vectors(p)
        for suffix,lam in [('Pool',alpha),('Away',1.)]:
            m={k:d[k] for k in ("params","n","rs","basis","names","spin","ceiling","inverseWidth") if k in d}
            m.update(parent=label(p,128,31,"D"),weight=float(lam),
                     sources=[label(p,128,r,"Smooth") for r in range(30,34) if r!=31 or suffix=="Pool"],
                     w=d['w']+delta[0]+lam*delta[1])
            out("guide31"+p+suffix,m)
        np.testing.assert_allclose(data("guide31"+p+"Pool")["w"],
            .3*np.array(data(label(p,128,31,"Smooth"))["w"])+.7*np.array(data("guide31"+p+"Away")["w"]),
            rtol=0,atol=1.e-11)


def evaluate(p,n,r,x,y):
    d,delta,alpha=vectors(p,n,r)
    basis=Basis(n,**d["basis"])
    assert basis.names==d["names"]
    k=5.e5/(n*r**2)
    assert x.shape[2:]==(n,2) and x.shape[:2]==y.shape[:2]
    assert x.dtype==y.dtype==np.float64
    vals=[]
    for z in x:
        u,v=[basis.ev(z,a) for a in delta]
        def dot(a,b):
            return k*np.einsum('ij,ij->i',a[:,2:],b[:,2:])
        vals.append(np.stack((u[:,0],v[:,0],dot(u,u),dot(u,v),dot(v,v)),1))
    u,v,a,b,c=np.stack(vals).transpose(2,0,1)
    # Check Laplacian and score linearity independently from the energy identity.
    z=x[0,:32]
    f=basis.ev(z,delta[0]+alpha*delta[1])
    combined=basis.ev(z,np.asarray(d["w"])+delta[0]+alpha*delta[1])-basis.ev(z,d["w"])
    np.testing.assert_allclose(f,combined,rtol=1.e-10,atol=1.e-8)
    np.testing.assert_allclose(k*(f[:,2:]**2).sum(1),(a+2*alpha*b+alpha**2*c)[0,:32],atol=1e-10)
    w,e=y[:,:,0],y[:,:,1]
    items={'D':ratio_rows(e,w)}
    overlap={}
    for name,lam in [('Smooth',0.),('Pool',alpha),('Away',1.)]:
        field=u+lam*v
        cost=a+2*lam*b+lam**2*c
        assert cost.min()>-1e-11
        rw=np.exp(2*(field-field.max()))
        items[name]=ratio_rows(e+cost,w*rw)
        overlap[name]=dict(sd=field.std(),fraction=rw.mean()**2/(rw*rw).mean(),
                           maxRelative=rw.max()/rw.mean(),meanCost=np.sum(w*rw*cost)/np.sum(w*rw))
    forms={k:{k:1} for k in items}
    forms.update({k+'Gain':{'D':1,k:-1} for k in ('Smooth','Pool','Away')})
    forms.update(PoolOverSmooth={'Smooth':1,'Pool':-1},AwayOverSmooth={'Smooth':1,'Away':-1})
    g=summarize(items,forms)
    g.update(overlap=overlap,alpha=alpha)
    assert min(x['minDelete'] for x in g['weights'].values())>0
    return g


def filename(p,i,t,n=128,r=31):
    return f'transfer{n}r{r}'+tag(p,i,t)


def arm(p,i,t,n=128,r=31):
    start=time.monotonic()
    if i in ('U','V'):
        key=label(p,n,r,i)+'1'+str(t)
        cfg=data(key)
        assert cfg['valid'] and cfg['fit']==label(p,n,r,"D")
        with np.load(Path('work/day',key+'.npz')) as f:
            x,y=f['x'],f['rows']
        info=archived(label(p,n,r,'Smooth'))['holdout'] if i=='U' else archived('smoothRepeat')[label(p,n,r,'Smooth')]['paired']
    else:
        assert n==128 and r==31
        key,cfg,x,y,_=load_arm(p,i,t)
        info=None
    g=evaluate(p,n,r,x,y)
    if info:
        np.testing.assert_allclose(g['stats']['SmoothGain']['value'],info["twists"][t]["gain"],atol=EPS,rtol=0)
    else:
        np.testing.assert_allclose(g['stats']['D']['value'],read(tag(p,i,t))["stats"]["E"]["value"],atol=EPS,rtol=0)
    g.update(key=key,seed=cfg["seed"],seconds=time.monotonic()-start,
             peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    write(filename(p,i,t,n,r),g)
    print(key,*[np.round(g["stats"][k]["value"],5) for k in ("SmoothGain","PoolOverSmooth","AwayOverSmooth")],
          round(g["seconds"],2),flush=True)
    return g


def table(reps,n=128,r=31):
    records={(i,p,t):read(filename(p,i,t,n,r)) for i in reps for p in 'GC' for t in range(2)}
    assert len({a['seed'] for a in records.values()})==len(records)
    a=pool(records,list(next(iter(records.values()))["forms"]))
    a['minOverlap']=min(j['fraction'] for s in records.values() for j in s['overlap'].values())
    a['minSigned']=min(j['ESS'] for s in records.values() for j in s['weights'].values())
    a['minDelete']=min(j['minDelete'] for s in records.values() for j in s['weights'].values())
    write(f"gain{n}r{r}"+''.join(map(str,reps)),a)
    print(n,r,'pool improvement',*[np.round(a['all']['PoolOverSmooth'][p]['value'],5) for p in ('G','C')],flush=True)
    return a


if __name__=='__main__':
    if sys.argv[1]=='models':
        models()
    else:
        assert sys.argv[1] in ('past','fresh','pool')
        reps=['U','V'] if sys.argv[1]=='past' else list(map(int,sys.argv[2:]))
        if sys.argv[1]!='pool':
            for i in reps:
                for p in 'GC':
                    for t in range(2):
                        arm(p,i,t)
        table(reps)
