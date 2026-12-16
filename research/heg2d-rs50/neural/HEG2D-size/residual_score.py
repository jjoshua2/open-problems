# SPDX-License-Identifier: Apache-2.0
"""One- and two-scalar reoptimization. Keep whole chains apart."""
from residual_bank import *
from scipy.optimize import minimize_scalar, minimize
from base import weights
import json
cases=['trishort30:8','trishort42:8','metric:16','tri42:16','dense:16','trishort16:8','trishort50:8']
def load(s):
    name,m=s.split(':')
    z=np.load(cb.root/(name+'_arms.npz'))[key(int(m))]
    t=np.load(folder/(s.replace(':','_')+'.npz'))
    return np.concatenate([z,t['terms']],axis=2),t['pressure']
def cost(a,x,y):
    z,e,g,n,l,d,h,b,c=np.moveaxis(a,-1,0)
    return np.stack([z+2*(x*g+y*n),e+x*l+y*d+x*x*h+2*x*y*b+y*y*c],axis=-1)
def objective(a,x,y):
    v=cost(a,x,y)
    return np.sum(weights(v[...,0])*v[...,1])
def opt(a,y):
    f=lambda x:objective(a,x,y)
    fit=minimize_scalar(f,method='bounded',bounds=(-3.,3.),options=dict(xatol=2.e-6))
    assert fit.success
    return fit.x
def estimate(a):
    x0=opt(a,0)
    x1=opt(a,-1)
    w=weights(a[:,:,0])
    h,b,c=[np.sum(w*q) for q in np.moveaxis(a[:,:,-3:],2,0)]
    return np.array([x0,x1,x1-x0,b/h,b/np.sqrt(h*c)])
def train(a):
    def fit(fun,bounds):
        res=minimize_scalar(fun,method='bounded',bounds=bounds)
        assert res.success
        return res.x
    def amp(x):return fit(lambda y:objective(a,x,y),(-1.,1.))
    res=minimize(lambda t:objective(a,*t),[0.,0.],bounds=[(-2,2),(-1,1)],method='L-BFGS-B',options={'eps':1.e-5,'ftol':1.e-13})
    assert res.success,res.message
    return dict(base=[0.,0.],added=[1.,0.],tune_g=[opt(a,0),0.],tune_n=[0.,amp(0.)],forced=[1.,amp(1.)],joint=res.x)
def score(s):
    name=s.split(':')[0]
    a,p=load(s)
    v=estimate(a)
    err=np.std([estimate(np.delete(a,i,0)) for i in range(24)],axis=0,ddof=1)*23/np.sqrt(24)
    par=dict(base=[0,0],added=[1,0],off=[0,-1],off_added=[1,-1],fit=[v[0],0],off_fit=[v[1],-1])
    sel=np.arange(24)%4<2
    held=train(a[sel])
    ok=cs.safety(name)['ok'] and max(json.loads((cb.root/(name+'_checks.json')).read_text())['pressure'].values())<0
    def audit(arr,points,tests):
        q={k:cost(arr,*b) for k,b in points.items()}
        press={k:(p@np.r_[1.,b]).max() for k,b in points.items()}
        gains={}
        for k,j in tests:
            gains[k+'_'+j]=cs.compare([q[k],q[j]],{0:1,1:-1},ok and max(press[k],press[j])<0)
        return dict(arms={k:cs.describe(q[k]) for k in points},pressure=press,gains=gains)
    allrows=audit(a,par,[('base','added'),('base','off'),('off','off_added'),('base','fit'),('off','off_fit')])
    tests=[('base',j) for j in ('added','tune_g','tune_n','forced','joint')]+[('tune_n','forced'),('tune_n','joint')]
    training=audit(a[sel],held,tests)
    valid=audit(a[~sel],held,tests)
    # Estimates of coefficients are descriptive. Reject the paired shift if either optimum is not supported.
    use=all(allrows['gains'][k]['admit'] for k in ['base_fit','base_off','off_off_fit']) and np.max(abs(v[:2]))<2.999
    print(s,v.round(3),err.round(3),use,flush=True)
    for tab in (allrows,valid):
        print([(k,np.round(q['value'],2).tolist(),q['admit']) for k,q in tab['gains'].items()],flush=True)
    return dict(est=v,se=err,admit_shift=bool(use),all=allrows,trained=held,training=training,validation=valid)
if __name__=='__main__':
    for s in sys.argv[1:] or cases:save(folder/(s.replace(':','_')+'_results.json'),score(s))
