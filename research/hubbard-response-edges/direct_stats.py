"""Prespecified direct-sampling replay. Requires NumPy and analyze.py, no C++."""
from analyze import paired,save
import numpy as np
import sys

REF={16:-.760047,32:-.758635}
REF_SE={16:.000024,32:.000020}

def parts(ly):
    d={}
    for k in range(2 if ly==16 else 4):
        with np.load(f'direct{ly}_part{k}.npz') as z:
            for key in z:
                d.setdefault(key,[]).append(z[key])
    a={k:np.concatenate(v) if k in ('X','x','y','rows','m') else
       max(v) if k=='err' else v[0] for k,v in d.items()}
    for k in ('w','seed','stride'):
        assert all(np.array_equal(v,a[k]) for v in d[k])
    assert a['x'].shape[:2]==((128,32) if ly==16 else (256,64))
    assert np.all(a['rows']//a['stride']==np.arange(len(a['rows']))[:,None])
    assert a['err']<1.e-7
    return a

def combine(o,w):
    norm=o[...,0].max(-1)
    v=w*o[...,1]*np.exp(o[...,0]-norm[...,None])
    s=v.sum(-1)
    assert np.all(s!=0) and np.isfinite(o).all()
    return norm+np.log(abs(s)),np.sign(s),(v*o[...,2]).sum(-1)/s

def ingredients(ly,d):
    w=d['w']
    l,s,e=combine(d['x'],w)
    t,u,h=combine(d['y'],w)
    j=(d['rows'],np.arange(e.shape[1]))
    m=d['m']
    r=np.exp(-abs(l[j]-t))
    coef=int(d['stride'])*m[...,0]*m[...,1]*s[j]*u*r/(1+r*r)/(6*ly)
    return e,h,j,coef

def evaluate(args,f,fy):
    e,h,j,coef=args
    edge=np.zeros_like(e)
    edge[j]=coef*(f[j]-fy)**2
    return np.stack([e,np.ones_like(e),e*f*f+edge,f*f,abs(edge),edge],-1)

def metrics(ly,d):
    args=ingredients(ly,d)
    e,h,j,coef=args
    ref=REF[ly]
    se=lambda v:v.mean(0).std(ddof=1)/np.sqrt(v.shape[1])
    change=e[len(e)//2:]-e[:len(e)//2]
    phase=d['phase'][128:]
    p0=np.bincount(phase.ravel(),minlength=len(d['w']))/phase.size
    print(ly,'selected fractions',p0,'proposal weights (before conditioning)',d['w']/sum(d['w']))
    print('component sampler',d['warmup'],'max proposal log error',d['diag'][:,-1].max())
    print('E',e.mean(),se(e),'vs PR',ref-e.mean(),np.hypot(se(e),REF_SE[ly]))
    for a in (.06,.12):
        F=lambda energy:1-a*np.tanh((energy-ref)*6*ly/1.5)
        mat=evaluate(args,F(e),F(h))
        r=paired(mat)
        assert abs(r['host_se']-se(e))<1.e-12
        row=dict(ly=ly,seed=int(d['seed']),a=a,ref=ref,ref_se=REF_SE[ly],**r,
                 late_minus_early_se=se(change),min_e=e.min(),max_e=e.max(),
                 parent_sd=e.std(ddof=1),accept=d['accept'][128:].mean(),
                 changed_phase=np.mean(np.diff(phase,axis=0)!=0),
                 peak_log_error=float(d['err']),n_edges=coef.size)
        for name in ['host','candidate']:
            diff=ref-r[name]
            err=np.hypot(r[name+'_se'],REF_SE[ly])
            row.update({name+'_gain_vs_pr':diff,name+'_vs_pr_se':err,name+'_vs_pr_z':diff/err})
        print(a,'gain',-r['delta'],r['delta_se'],'abs cost gain',-r['unsigned_delta'],r['unsigned_se'])
        yield row

if __name__=='__main__':
    for ly in (list(map(int,sys.argv[1:])) or [16,32]):
        save(f'direct{ly}.csv',list(metrics(ly,parts(ly))))
