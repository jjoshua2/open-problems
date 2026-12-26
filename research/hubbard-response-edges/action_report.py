"""Full-neighbor tests of cheap nonlinear and nodal perturbations. Archive aggregated actions."""
from pathlib import Path
from action_study import matrix,read,fit,diff,REF,BETA,GAMMA,save
from pole import compute,dataset
import numpy as np
import sys
TRIALS={'pooled':[BETA,GAMMA,0.],'strong':[.035,.010,0.],'release':[.055,.026,-.016]}
def pad(c,n=7):return np.pad(np.array(c),(0,n-len(c)))
def covar(d):
    y=d[...,0,:];z=d[...,1,:]
    N=y[...,None]*y[...,None,:]
    H=y[...,None]*z[...,None,:]
    return np.stack([.5*(H+H.swapaxes(-1,-2)),N],-3)
def check(name,v):
    if v.shape[-1]!=8 or not np.isfinite(v).all():raise ValueError(name)
    np.testing.assert_allclose(v[...,0,0],1.,rtol=0.,atol=2e-10)
    assert v.shape[:2]==((128,32) if name==16 else (32,64))
def pack(n):
    a=read(n)
    check(n,a)
    for i,part in enumerate(np.array_split(a,2)):
        np.savez_compressed(f'actions{n}_{i}.npz',d=part)
def stored(n):
    a=np.concatenate([np.load(f'actions{n}_{i}.npz')['d'] for i in (0,1)])
    check(n,a)
    return a
def score(ly,d,rule,c,estimator,Z):
    ref=np.r_[1.,c]
    a,b,w=diff(Z,c)
    P=pad(TRIALS['pooled'],len(c))
    dp,sp,_=diff(Z,c,P)
    r=dict(ly=ly,estimator=estimator,rule=rule,rows=Z.shape[0],chains=Z.shape[1],
           delta=a,se=b,worst_leave_out=w,vs_pooled=dp,vs_pooled_se=sp)
    if d is not None:
        u=d[...,0,:]@ref
        r.update(sign_flips=int((u<0).sum()),max_change=max(abs(u.ravel()-1)),
                 max_weight_share=np.max(u*u)/np.sum(u*u))
    else:r.update(sign_flips=None,max_change=None,max_weight_share=None)
    if estimator in ['full','direct_edge','direct_damped','uncontrolled']:
        print(ly,estimator,rule,'gain se worst vs_pooled se',
              np.round([-1e6*a,1e6*b,-1e6*w,-1e6*dp,1e6*sp],2),'sign flips',r['sign_flips'])
    return r

def regress(n,d):
    a,h=d[...,0,:],d[...,1,:]
    e=(h[...,0]-REF[n])*n*6
    z=a[...,3]/2
    K=e-.5*h[...,3]*n*6+REF[n]*(n*6)*z
    t=np.sqrt(n/16)
    raw=np.tanh(K/(2*t))
    res=np.tanh((K+3*z)/(2*t))
    def corr(x,y):return np.corrcoef(x.ravel(),y.ravel())[0,1]
    def r2(X):
        x=X.reshape(-1,X.shape[-1]); y=e.ravel()
        c=np.linalg.lstsq(x-x.mean(0),y-y.mean(),rcond=None)[0]
        return 1-(y-x@c).var()/y.var()
    return dict(ly=n,n=len(e.ravel()),corr_k_z=corr(K,z),raw_R2=corr(e,raw)**2,
                residual_R2=corr(e,res)**2,linear_R2=r2(np.stack([K,z],-1)),
                expanded_R2=r2(np.stack([raw,a[...,1],a[...,2],a[...,5],z],-1)))

def main():
    out=[]; reg=[]
    for n in (16,32):
        if '--pack' in sys.argv:pack(n)
        d=stored(n)
        reg.append(regress(n,d))
        print(reg[-1])
        for est,Z in [('full',matrix(d)),('uncontrolled',covar(d))]:
            for name,c in TRIALS.items():out.append(score(n,d,name,pad(c),est,Z))
        for tag in (['direct','bridge','rep','pool'] if n==16 else ['direct','bridge']):
            ds=dataset(n,tag)
            for mode,cut in [('edge',np.inf),('damped',1.),('diagonal',0.)]:
                Z=compute(ds,cut=cut)
                for name,c in TRIALS.items():out.append(score(n,None,name,c,tag+'_'+mode,Z))
    save('action_report.csv',out);save('action_regression.csv',reg)
if __name__=='__main__':main()
