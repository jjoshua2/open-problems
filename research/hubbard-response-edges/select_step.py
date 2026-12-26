"""Deterministic amplitude with fewer component energy calls. Keep the full parent in every energy estimator."""
import numpy as np
import csv
from step_curve import basis
from joint import REF,contrast,cost,kernel,local
from direct_stats import evaluate,ingredients,parts
from analyze import save,paired
from bridge_stats import read,weights,STRIPES

def coefficients():
    with open('step_coeff.csv') as f:
        return np.array([float(r['increment']) for r in csv.DictReader(f) if r['fit']=='mixed'])

def choose(t,rule):
    # t is a signed, weighted component amplitude, divided by a positive common scale.
    # Include exact ties, preserving the symmetry of the sum.
    a=abs(t)
    if rule[0]=='k':
        k=min(t.shape[-1],int(rule[1:]))
        c=np.partition(a,-k,axis=-1)[...,-k,None]
    elif rule[0]=='r':c=a.max(-1,keepdims=True)*float(rule[1:])
    else:raise ValueError(rule)
    return a>=c

def factor(t,e,mask,ly,c):
    # An omitted component has reference energy ONLY inside the multiplier.
    d=((t*(e-REF[ly]))*mask).sum(-1)/t.sum(-1)
    return 1+basis(REF[ly]+d,ly)@c

def step(o,w,rule,ly,c):
    t=w*o[...,1]*np.exp(o[...,0]-o[...,0].max(-1,keepdims=True))
    mask=choose(t,rule)
    return factor(t,o[...,2],mask,ly,c),mask.sum(-1)

def test(ly,label,state):
    c=coefficients()
    w=np.ones(8) if state=='eight' else np.array([1.,np.sqrt(2.),1.])
    if label=='direct':
        d=parts(ly);k=ingredients(ly,d)
        assert np.array_equal(w,d['w'])
        x,y=d['x'],d['y']
        def apply(f,g):
            ans=evaluate(k,f,g)
            return ans[...,:2],ans[...,2:]
        def callcount(z):return float(z.mean())
        fx,fy=k[:2]
    else:
        x,y,r,m=read(ly,label=='rep')
        k=kernel(x,y,r,m,ly,STRIPES[state])
        weight=weights(x)
        b=local(k,ly,0.)*weight
        def apply(f,g):return b[...,:2],cost(k,f,g)*weight
        denom=k[0]*weight
        def callcount(z):return float((denom*z).sum()/denom.sum())
        def group(x):
            return np.stack([np.roll(x,-i,-2) for i in range(len(w))],-2)
        x,y=group(x),group(y)
        fx,fy=k[1:3]
    _,full=apply(1+basis(fx,ly)@c,1+basis(fy,ly)@c)
    for rule in ['k1','k2','k3','k4','k8','r0.25','r0.1','r0.05','r0.025','r0.01']:
        f,n=step(x,w,rule,ly,c);g,_=step(y,w,rule,ly,c)
        a,v=apply(f,g)
        if rule=='k8':np.testing.assert_allclose(v,full,rtol=2.e-11,atol=2.e-12)
        q=paired(np.concatenate([a,v],-1))
        diff,se,worst=contrast((1,v),(-1,full))
        out=dict(ly=ly,label=label,state=state,rule=rule,mean_actions=callcount(n),
                 vs_full=diff,vs_full_se=se,worst_vs_full=worst,**q)
        if rule in ('k1','k2','k3','k8','r0.1','r0.025'):
            print(ly,label,state,rule,round(out['mean_actions'],2),
                  *[round(out[k]*1.e6,1) for k in ('delta','delta_se','vs_full','vs_full_se','unsigned_delta')])
        yield out

if __name__=='__main__':
    out=[]
    for n,s in [(16,'eight'),(32,'three'),(32,'eight')]:
        for tag in (['direct','bridge','rep'] if n==16 else ['direct','bridge'] if s=='three' else ['bridge']):
            out.extend(test(n,tag,s))
    save('select_step.csv',out)
