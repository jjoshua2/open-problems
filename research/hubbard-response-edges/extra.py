"""Prespecified wider step, analytic window and degree-balanced cross-checks."""
import numpy as np
from joint import data,local,kernel,STATES,contrast,diff
from analyze import save,paired
from pathlib import Path

def degree(x):
    q=x.reshape(*x.shape[:-1],6,-1)
    return sum(np.count_nonzero((q^np.roll(q,1,i))&b,axis=(-1,-2)) for i in [-1,-2] for b in [1,2])

def meta(ly,seed):
    if isinstance(seed,tuple):
        return tuple(np.concatenate(z,1) for z in zip(*(meta(ly,s) for s in seed)))
    x,y,r,m=data(ly,seed)
    X=np.load('runs.npz')[f'{ly}_{seed}_x_X'] if seed!=933 else np.load(f'{ly}_933_fresh.npz')['X']
    p=X[r,np.arange(X.shape[1])]
    np.testing.assert_array_equal(degree(p),m[...,0])
    Y=p.copy()
    for j in (2,3):
        Y[(*np.indices(r.shape),m[...,j])]^=m[...,4].astype(np.int8)
    return x,y,r,np.concatenate([m,degree(Y)[...,None]],-1)

def estimate(ly,label,d):
    out=[]
    spec=dict(STATES,root2={0:1,1:2**.5,2:1})
    for mode in ['individual','mixture','degree']:
        k={s:kernel(*d,ly,shifts,mode) for s,shifts in spec.items()}
        b={s:local(x,ly,0.) for s,x in k.items()}
        host='one' if ly==32 else 'eight'
        for a,tau in [(.06,1.5),(.12,1.5),(.12,3.)]:
            v={s:local(x,ly,a,tau) for s,x in k.items()}
            for s,r in v.items():
                u=paired(np.concatenate([b[host][...,:2],r],-1))
                out.append(dict(ly=ly,seed=label,estimator=mode,state=s,alpha=a,tau=tau,**u,
                       own=diff(b[s],r)['delta'],own_se=diff(b[s],r)['se'],
                       vs_two=diff(v['two'],r)['delta'],vs_two_se=diff(v['two'],r)['se'],
                       vs_small=diff(local(k[s],ly,.06),r)['delta'],vs_small_se=diff(local(k[s],ly,.06),r)['se']))
                if (s=='eight' or (ly==32 and s in ('two','root2'))) and (mode=='individual' or a==.06):
                    print(ly,label,mode,s,a,tau,*[round(1e6*out[-1][m]) for m in ['delta','delta_se','vs_two','vs_two_se','vs_small','vs_small_se']])
    return out
if __name__=='__main__':
    out=[]
    for ly in (16,32):
        for label,seed in [('reused',(735,791)),('933',933)]:
            if seed==933 and not Path(f'{ly}_933_fresh.npz').exists():continue
            out+=estimate(ly,label,meta(ly,seed))
    save('extra.csv',out)
