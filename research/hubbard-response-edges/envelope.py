"""Bridge estimator for signed steps, including when the projected amplitude vanishes."""
import numpy as np
from analyze import vectors,save,paired
from bridge_stats import weights,read,STRIPES
from joint import REF,contrast,cost,kernel
from step_curve import basis
from select_step import coefficients

rules=['mixed','half','absolute','norm','rms','before']
class Point:
    def __init__(self,o,w,source='bridge'):
        self.w=w
        a,n=vectors(o)
        s=np.sqrt(1+a.sum(-1)**2/3)
        ids=(np.arange(o.shape[-2])[:,None]+np.arange(len(w)))%o.shape[-2]
        if source=='mixture':s=np.ones_like(s)
        elif source=='direct':
            assert a.shape[-1]==len(w)
            s=abs((a*w).sum(-1))
            ids=ids[:1]
        elif source!='bridge':raise ValueError(source)
        assert (s>0).all()
        self.pivot=n[...,0]+np.log(s)
        self.a=v=(a/s[...,None])[...,ids]*w
        self.e=o[...,2][...,ids]
        self.A=v.sum(-1)
        self.h=(v*self.e).sum(-1)
        self.norm=(v**2).sum(-1)
        self.cross=(v*v*self.e).sum(-1)
        self.ab=abs(v).sum(-1)

    def response(self,rule,ly,c):
        r=REF[ly]
        if rule=='before':return (self.a*(basis(self.e,ly)@c)).sum(-1)
        if rule=='raw':return np.zeros_like(self.A)
        size={'mixed':abs(self.A),'half':(abs(self.A)+self.ab)/2,
              'absolute':self.ab,'norm':np.sqrt(self.norm),'rms':np.sqrt(self.norm/len(self.w))}[rule]
        d=self.h-r*self.A
        z=np.divide(d,size,out=np.zeros_like(d),where=size>0)
        return size*(basis(r+z,ly)@c)

def estimator(x,y,rows,m,L,D,F,lam):
    # All stored amplitudes and Hamiltonian actions scaled by sqrt(bridge density).
    j=rows,np.arange(x.A.shape[1])
    stride=len(x.A)//len(y.A)
    t=np.exp(-abs(x.pivot[j]-y.pivot))
    q=m[...,0]*m[...,1]*(t/(1+t*t))*(stride/L)
    def ratio(d,p):
        v=p.A**2+lam**2*p.norm
        assert (v>0).all()
        return d*d/v
    r,s=ratio(D,x),ratio(F,y)
    dot=x.A[j]*y.A+lam**2*(x.a[j]*y.a).sum(-1)
    loc=(x.A+2*D)*x.h+r*(x.A*x.h+lam**2*x.cross)
    corr=q[...,None]*((r[j]+s)*dot-2*D[j]*F)
    edge=np.zeros(x.A.shape[:2]);stress=edge.copy()
    edge[j]=corr.sum(-1);stress[j]=abs(corr).sum(-1)
    return np.stack([loc.sum(-1)+edge,((x.A+D)**2).sum(-1),stress,edge],-1)

def study(ly,rep):
    a,b,j,m=read(ly,rep)
    w=np.ones(8) if ly==16 else np.sqrt([1,2,1])
    x,y=Point(a,w),Point(b,w)
    c=coefficients()
    def pair(rule):return x.response(rule,ly,c),y.response(rule,ly,c)
    raw=estimator(x,y,j,m,6*ly,*pair('raw'),.5)
    k=kernel(a,b,j,m,ly,STRIPES['eight' if ly==16 else 'three'])
    usual=cost(k,1+basis(k[1],ly)@c,1+basis(k[2],ly)@c)*weights(a)
    old=pair('mixed')
    check=estimator(x,y,j,m,6*ly,*old,0.)
    # The two balances have different edge noise. Diagonal and norm must agree.
    np.testing.assert_allclose(check[...,1],usual[...,1],atol=1e-12)
    np.testing.assert_allclose(check[...,0]-check[...,3],usual[...,0]-usual[...,3],atol=1e-12)
    for lam in (.5,.1,1.):
        ref=estimator(x,y,j,m,6*ly,*old,lam)
        for rule in rules:
            d,f=pair(rule)
            cand=estimator(x,y,j,m,6*ly,d,f,lam)
            v=paired(np.concatenate([raw[...,:2],cand],-1))
            h,se,worst=contrast((1,cand),(-1,ref))
            g,t,_=contrast((1,cand),(-1,usual))
            # Origins can be exact duplicates. Record row counts separately.
            flips=(x.A+d)*x.A<0
            row=dict(ly=ly,run='rep' if rep else 'bridge',aux=lam,rule=rule,
                     flips=int(flips.sum()),rows_flipped=int(flips.any(-1).sum()),
                     raw_mass_on_flips=(x.A[flips]**2).sum()/(x.A**2).sum(),
                     candidate_mass_on_flips=((x.A+d)[flips]**2).sum()/((x.A+d)**2).sum(),
                     vs_mixed=h,vs_mixed_se=se,worst_vs_mixed=worst,
                     vs_earlier_estimator=g,vs_earlier_se=t,**v)
            if lam==.5 or rule=='half':
                print(ly,row['run'],lam,rule,row['rows_flipped'],'raw and vs mixed (millionths), edge share',
                      np.round([-1e6*v['delta'],1e6*v['delta_se'],-1e6*h,1e6*se,v['max_abs_edge_share']],4),flush=True)
            yield row

if __name__=='__main__':
    save('envelope.csv',[r for ly,re in [(16,False),(16,True),(32,False)] for r in study(ly,re)])
