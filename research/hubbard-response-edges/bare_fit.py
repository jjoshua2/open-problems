"""Fit on the first 16 bridge only. Evaluate the preregistered rules and the transferred step."""
import csv
from pathlib import Path
import numpy as np
from joint import REF,kernel,local,cost,contrast
from analyze import save,paired,vectors
from bridge_stats import weights,STRIPES,read,window
from pack_inverse import BETA,GAMMA
from step_curve import basis
from motif import child

def point(o,H,shifts,ly):
    v=vectors(o)[0]
    a=window(v,shifts)
    b=window(v*o[...,3],shifts)/a
    k=window(v*(H-REF[ly]*o[...,3]),shifts)/a*(6*ly)
    return 1-b,k

names=['bare','residual','odd','even','response_cross','saturation']
def features(z,k,ly):
    t=2*z
    b=np.tanh(k/(2*np.sqrt(ly/16)))
    u=np.tanh((k+3*z)/(2*np.sqrt(ly/16)))
    q=t/(1+t*t);r=t*q
    return np.stack([b,u,q,r,u*q,u*r],axis=-1)

def inputs(ly,tag,key=None):
    x,y,r,m=read(ly,tag=='rep')
    values=[]
    for j in range(4):
        with np.load(f'bare_{tag}{ly}_{j}.npz') as d, np.load(f'{tag}{ly}_part{j}.npz') as a:
            z=child(a['X'],a['rows']-20*j,a['m'])
            assert np.array_equal(np.vstack([a['X'],z]).reshape(-1,6*ly),d['X'])
            values.append((d['x'],d['y']))
    H,J=(np.concatenate(t) for t in zip(*values))
    w=STRIPES[key or ('eight' if ly==16 else 'three')]
    K=kernel(x,y,r,m,ly,w)
    z,k=point(x,H,w,ly)
    u,p=point(y,J,w,ly)
    return K,weights(x),features(z,k,ly),features(u,p,ly),z,k

def fit(data):
    K,R,b,y,_,_=data
    w,e,_,j,q=K
    w=w*R
    s=w*(e-(e*w).sum()/w.sum())
    t=b[j]-y
    edge=(.5*q+.5*abs(q))*R[j]
    def quadratic(a,h):
        a=a.reshape(-1,a.shape[-1])
        return a.T@(h.reshape(-1,1)*a)/w.sum()
    g=np.einsum('...a,...->a',b,s,optimize=True)/w.sum()
    A=quadratic(b,s)+quadratic(t,edge)+.004*np.eye(len(g))
    assert np.linalg.eigvalsh(A)[0]>0
    c=-np.linalg.solve(A,g)
    return c/max(1.,abs(c).sum()/.14)

def study(ly,tag,key,data,c):
    K,R,b,y,z,k=data
    w,e,h,j,q=K
    with open('step_coeff.csv') as f:
        m=np.array([float(t['increment']) for t in csv.DictReader(f) if t['fit']=='mixed'])
    def trial(a,d):return cost(K,1+a,1+d)*R
    ref=local(K,ly,0.)*R
    old=np.array([0.,0.,BETA,GAMMA,0.,0.])
    pooled=trial(b@old,y@old)
    r=basis(e,ly)@m;s=basis(h,ly)@m
    mixed=trial(r,s)
    v=w*R
    def avg(a):return (a*v).sum()/v.sum()
    def cor(a,d):
        a=a-avg(a);d=d-avg(d)
        return avg(a*d)/(avg(a*a)*avg(d*d))**.5
    predictions=[('pooled',pooled),('plain',trial(-.025*b[...,0],-.025*y[...,0])),
      ('residual',trial(-.025*b[...,1],-.025*y[...,1])),
      ('fit',trial(b@c,y@c)),('mixed',mixed),('add',trial(r+b@c,s+y@c))]
    for name,a in predictions:
        ans=paired(np.concatenate([ref[...,:2],a],-1))
        row=dict(ly=ly,run=tag,state=key,rule=name,corr_z_k=cor(z,k),corr_plain=cor(b[...,0],e),
                 corr_residual=cor(b[...,1],e),corr_fit=cor(-b@c,e),**ans)
        for other,d in [('pooled',pooled),('mixed',mixed),('simple',predictions[1][1])]:
            delta,se,_=contrast((1,a),(-1,d))
            row.update({'vs_'+other:delta,'vs_'+other+'_se':se})
        print(ly,tag,key,name,*[round(row[v]*1e6,2) for v in ('delta','delta_se','unsigned_delta','unsigned_se','vs_pooled','vs_pooled_se','vs_mixed','vs_mixed_se')],flush=True)
        yield row

def run(onlyfit=False):
    d=inputs(16,'bridge','eight')
    candidate=fit(d)
    if onlyfit:
        # Do not replace the frozen transfer coefficients when replaying the fit.
        save('bare_refit.csv',[dict(name=n,weight=v) for n,v in zip(names,candidate)])
    with open('bare_coeff.csv') as f:
        rows=list(csv.DictReader(f))
    assert [r['name'] for r in rows]==names
    c=np.array([float(r['weight']) for r in rows])
    np.testing.assert_allclose(candidate,c,rtol=0,atol=2e-12)
    print('refit max difference',abs(c-candidate).max(),flush=True)
    print('trained on 16 bridge',c,flush=True)
    out=list(study(16,'bridge','eight',d,c))
    if onlyfit:return
    for ly,tag,key in [(16,'rep','eight'),(32,'bridge','three'),(32,'bridge','one'),(32,'bridge','eight')]:
        out.extend(study(ly,tag,key,inputs(ly,tag,key),c))
    save('bare_test.csv',out)
if __name__=='__main__':
    import sys
    run('--fit' in sys.argv)
