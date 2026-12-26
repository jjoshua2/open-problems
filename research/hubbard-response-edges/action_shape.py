"""Transfer the even part of the response and test continuous selection of component actions."""
import numpy as np
from analyze import vectors,save,paired
from bridge_stats import read,weights,STRIPES
from joint import REF,kernel,local,cost,contrast
from step_curve import basis
from select_step import coefficients

def data(ly,rep=False):
    x,y,r,m=read(ly,rep)
    w=STRIPES['eight' if ly==16 else 'three']
    return x,y,kernel(x,y,r,m,ly,w),weights(x)
def mixed(e,ly):return basis(e,ly)@coefficients()
def even(t):return t**2/coefficients().sum()

def train(a):
    _,_,K,R=a
    w,e,h,j,q=K
    t,u=mixed(e,16),mixed(h,16)
    # Fit a single dimensionless coefficient of the even correction.
    v=w*R
    s=v*(e-(e*v).sum()/v.sum())
    edge=(q+abs(q))*.5*R[j]
    r,p=even(t),even(u)
    g=(s*(1+t)*r).sum()+(edge*(t[j]-u)*(r[j]-p)).sum()
    m=(s*r*r).sum()+(edge*(r[j]-p)**2).sum()
    assert m>0
    return float(np.clip(-g/m,-.5,.5))

def smooth(t,e,ly,cut,rule):
    # Supply the full signed amplitude terms. e for omitted components may be replaced by REF.
    size=abs(t);high=size.max(-1,keepdims=True)
    use=size>=cut*high
    if rule=='hard':a=use
    else:
        r=np.clip((size-cut*high)/(cut*high),0,1)
        a=r*r*(3-2*r)
    h=(a*t*(e-REF[ly])).sum(-1)
    b=t.sum(-1)
    if rule=='renorm':
        s=(a*t).sum(-1)
        # Regularized projection of the missing sum on the retained sum.
        den=(.1*high[...,0])**2
        h=h*(s*b+den)/(s*s+den)
    return 1+mixed(REF[ly]+h/b,ly),use.sum(-1)

def ramp(o,ly,cut,rule):
    w=np.ones(8) if ly==16 else np.array([1.,np.sqrt(2),1.])
    v=vectors(o)[0]
    def group(t):return np.stack([np.roll(t,-i,-1) for i in range(len(w))],-1)
    return smooth(w*group(v),group(o[...,2]),ly,cut,rule)

def test(a,ly,tag,coef):
    x,y,K,R=a
    w,e,h,j,q=K
    base=local(K,ly,0.)*R
    def trial(f,g):return cost(K,f,g)*R
    t,u=mixed(e,ly),mixed(h,ly)
    full=trial(1+t,1+u)
    curve=trial(1+t+coef*even(t),1+u+coef*even(u))
    def compare(d,rule,cut,actions,ref):
        z=paired(np.concatenate([base[...,:2],d],-1))
        r=dict(ly=ly,run=tag,rule=rule,cut=cut,actions=actions,**z)
        for key,v in [('mixed',full),('hard',ref)]:
            r[key],r[key+'_se'],r[key+'_worst']=contrast((1,d),(-1,v))
        if cut in (0,.1):
            print(ly,tag,rule,'actions, gain, unsigned, vs mixed, vs comparator (millionths)',
                  np.round([actions]+[r[k]*1e6*(1 if k.endswith('_se') else -1) for k in
                  ('delta','delta_se','unsigned_delta','unsigned_se','mixed','mixed_se','hard','hard_se')],3))
        return r
    yield compare(curve,'even',0,8 if ly==16 else 3,full)
    for cut in (.1,.05,.25):
        for rule in ('hard','ramp','renorm'):
            f,n=ramp(x,ly,cut,rule)
            g,_=ramp(y,ly,cut,rule)
            d=trial(f,g)
            if rule=='hard':ref=d
            yield compare(d,rule,cut,(n*w*R).sum()/(w*R).sum(),ref)
if __name__=='__main__':
    a=data(16)
    c=train(a)
    print('even coefficient',c)
    save('action_even_coeff.csv',[dict(fit='16_bridge',coefficient=c)])
    out=list(test(a,16,'bridge',c))
    out.extend(test(data(16,True),16,'rep',c))
    out.extend(test(data(32),32,'bridge',c))
    save('action_shape.csv',out)
