"""Sample component Hamiltonian actions for a linear stripe sum, keeping every norm exact."""
import numpy as np
from analyze import vectors,save
from joint import REF,contrast
from windows import source
from itertools import product

POLY=dict(single=[1],two=[1,1],three=[1,2**.5,1],even=[1,0]*4,eight=[1]*8)
TASKS=[(16,'eight','even'),(16,'single','eight'),(32,'single','two'),(32,'single','three'),(32,'two','three'),(32,'single','eight')]

def coeff(v,tag):
    c=np.array(POLY[tag])
    y=sum(h*np.roll(v,-j,-1) for j,h in enumerate(c))
    return v*sum(h*np.roll(y,j,-1) for j,h in enumerate(c))

def design(v,parent,trial,m,beta,anchor):
    # All selection probabilities are functions of the amplitudes alone.
    assert 1<=m<=8 and (m>1 or not anchor)
    a,b=coeff(v,parent),coeff(v,trial)
    u=a/a.sum(-1).mean()
    t=b/b.sum(-1).mean()
    importance=(abs(u-t)+.01*(abs(u)+abs(t)))/np.maximum(abs(v),1.e-15)**beta
    # Keep strictly positive inclusion probabilities even at coincident components.
    importance=importance/np.maximum(importance.max(-1,keepdims=True),1.e-20)+.001
    k=abs(v).argmax(-1)
    ix=(np.arange(len(v)),k)
    if anchor:importance[ix]=1.e6
    p=importance.copy()
    # Water filling gives inclusion probabilities proportional to importance up to 1.
    idx=(-p).argsort(-1)
    ordered=np.take_along_axis(p,idx,-1)
    tail=ordered[:,::-1].cumsum(1)[:,::-1]
    pre=np.arange(8)
    norm=((m-pre)/tail).max(-1)
    p=np.minimum(1.,p*norm[:,None])
    if m==8:p.fill(1.)
    np.testing.assert_allclose(p.sum(-1),m,rtol=0,atol=5.e-13)
    if anchor:assert (p[ix]==1.).all()
    return a,b,p,ix

def draw(p,uniform):
    # A uniform offset on a unit-spaced comb, selecting exactly m distinct shifts.
    c=np.cumsum(p,axis=1)
    c[:,-1]=np.rint(c[:,-1])
    y=np.floor(c+uniform[:,None]).astype(int)
    picks=np.diff(y,axis=1,prepend=0)
    assert picks.min()>=0 and picks.max()<=1
    return picks.astype(bool)

def conditional_var(p,w):
    # Integrate over every possible interval of the single random offset exactly.
    # Inclusion of each j changes only at a cumulative boundary mod 1.
    knots=(-p.cumsum(1)[:,:-1])%1
    z=np.concatenate([np.zeros((len(p),1)),np.sort(knots,axis=1),np.ones((len(p),1))],axis=1)
    mean=np.zeros(len(p));var=mean.copy();truth=w.sum(-1)
    for l,r in zip(z.T,z.T[1:]):
        # For intervals of zero width the chosen offset is immaterial.
        width=r-l
        q=draw(p,np.where(width>1.e-13,(l+r)*.5,.314159))
        err=((q/p)*w).sum(-1)-truth
        var+=width*err**2
        mean+=width*err
    assert abs(mean).max()<1.e-10
    return var

def stats(ly,parent,trial,o,m,beta,rho):
    v=vectors(o)[0].reshape(-1,8)
    e=o[...,2].reshape(-1,8)
    a,b,p,ix=design(v,parent,trial,m,beta,rho!=0)
    def mat(x):
        return np.stack([(x*e).sum(-1),x.sum(-1)],-1).reshape(*o.shape[:2],2)
    d,se,_=contrast((1,mat(a)),(-1,mat(b)))
    y=e-(REF[ly]+rho*(e[ix]-REF[ly]))[:,None]
    c=a/a.sum(-1).mean()-b/b.sum(-1).mean()
    extra=conditional_var(p,c*y).sum()/len(p)**2
    return dict(ly=ly,parent=parent,trial=trial,m=m,beta=beta,rho=rho,gain=d,full_se=se,
                added_se=np.sqrt(extra),combined_se=np.sqrt(se**2+extra),effort=(1+extra/se**2)*m/8)

def audit():
    out=[]
    for l,a,b in TASKS:
        src=source(l,(735,791))
        fresh=source(l,933)
        rows=[stats(l,a,b,src,m,beta,rho) for m,beta,rho in
              product(range(1,9),[0,.5,1],[0,.5,1]) if m>1 or rho==0]
        frozen=min(rows,key=lambda r:r['effort'])
        for r in rows:
            top=r is frozen
            out.append(dict(sample='735+791',selected=int(top),**r))
            if top or (r['rho']==0 and r['beta']==.5):
                z=stats(l,a,b,fresh,r['m'],r['beta'],r['rho'])
                out.append(dict(sample='933',selected=int(top),**z))
                if top:print(l,a,b,'actions',r['m'],'exponent',r['beta'],'anchor',r['rho'],
                    'effort',round(r['effort'],3),round(z['effort'],3),'fresh SE x1e6',round(z['full_se']*1.e6,1),round(z['combined_se']*1.e6,1),flush=True)
    save('subset.csv',out)
if __name__=='__main__':audit()
