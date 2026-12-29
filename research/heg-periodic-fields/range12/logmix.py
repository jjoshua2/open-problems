# SPDX-License-Identifier: Apache-2.0
"""Bounded log mixture on saved fields. This is a post hoc extension."""
from pathlib import Path
import argparse
import time
import resource
import numpy as np
from itertools import product
from scipy.optimize import minimize

from coupled import CAP
from ritz import data
from contrast import cases,heldout
from paths import DIR,read,eq,guard,panels,quality,sha,compact,enrich
from stats31 import ratio_rows

CORNERS=np.array(list(product([-1.,1.],repeat=4)))


def system(rs,idx):
    key,f,M,z,e,stat=data(rs,idx)
    U=np.log(f)
    W=z/z.sum()
    E=(W*e).sum()
    return key,f,(U,M,W,e-E),E,z,stat


def objective(trials,c):
    est=[]
    slopes=[]
    for U,M,z,e in trials:
        w=z*np.exp(2*(U@c))
        assert w.sum()>.5
        w=w/w.sum()
        j=M@c
        e1=e+j@c
        en=(w*e1).sum()
        est.append(en)
        slopes.append(2*(w[:,:,None]*(j+(e1-en)[:,:,None]*U)).sum((0,1)))
    return np.mean(est),np.mean(slopes,axis=0)


def fit_axis(trials,k):
    def fun(u):
        c=np.zeros(4)
        c[-k:]=u
        v,g=objective(trials,c)
        return v,g[-k:]
    rows=[]
    Q=np.unique(CORNERS[:,-k:],axis=0)
    for init in (np.zeros(k),np.eye(k)[-1]):
        opt=minimize(fun,init,jac=True,method='SLSQP',constraints=[
           dict(type='ineq',fun=lambda x:2-Q@x,jac=lambda x:-Q)],
           options={'ftol':1.e-11,'maxiter':100})
        assert opt.success and abs(opt.x).sum()<2+1.e-9,opt
        c=np.pad(opt.x,(4-k,0))
        val,g=objective(trials,c)
        # Maximum possible first-order decrease in the entire feasible set.
        # The scalar problem permits variation of the last component only.
        gap=g@c+2*abs(g[-k:]).max()
        assert gap<2.e-5,(c,val,g,gap)
        rows.append(dict(c=c,gain=-val,gap=gap,iterations=opt.nit))
    eq(rows[0]['gain'],rows[1]['gain'],1.e-8)
    return dict(**rows[1],otherStart=rows[0])


def derivative(trials):
    c=np.array([-.14,.19,.28,1.21])
    S=lambda x:objective(trials,x)[0]
    h=1.e-5
    d=np.array([(S(c+h*v)-S(c-h*v))/(2*h) for v in np.eye(4)])
    g=objective(trials,c)[1]
    eq(d,g,1.e-8)
    return abs(d-g).max()


def fit():
    start=time.monotonic()
    ritz=read(DIR/'ritzFit.json')
    out={}
    for p in 'GC':
        systems=[system(31,idx) for idx in cases(31,[]) if idx[3]==p]
        trials=[s[2] for s in systems]
        fit=fit_axis(trials,4)
        scale=fit_axis(trials,1)
        print(p,fit,scale,flush=True)
        held=[]
        for i in range(3):
            jj=[0,1,2]
            jj.remove(i)
            sub=[trials[k] for j in jj for k in (2*j,2*j+1)]
            u=fit_axis(sub,4)
            v=fit_axis(sub,1)
            r=ritz['jobs'][p]['dropDynamics'][i]['full']
            held.append(dict(log=u,scalar=v,ritz=r))
        out[p]=dict(log=fit,scalar=scale,derivative=derivative(trials),holdout=held,
             sources={s[0]:sha(DIR/('contrast'+s[0]+'.json')) for s in systems})
    compact(DIR/'logFit.json',dict(jobs=out,script=sha(Path(__file__)),ritz=sha(DIR/'ritzFit.json'),
            seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss))


def unshrink(U,M,rate):
    # Recover the less shrunken field from the stored capped one. At saturation
    # the derivative of tanh(atanh(x)/rate) tends to 0 when rate<1.
    assert 0<rate<=1
    if rate==1:
        return U,M
    x=np.clip(U/CAP,-1,1)
    good=abs(x)<1
    v=x.copy()
    v[good]=np.tanh(np.arctanh(x[good])/rate)
    d=np.zeros_like(x)
    d[good]=(1-v[good]**2)/(rate*(1-x[good]**2))
    return CAP*v,d*d*M


def run(rs,idx,model,ritz):
    start=time.monotonic()
    key,f,(U,M,w,e),E,z,stat=system(rs,idx)
    file=DIR/f'log{key}.json'
    stamp=dict(fit=sha(DIR/'logFit.json'),source=sha(DIR/f'contrast{key}.json'))
    if file.exists():
        j=read(file)
        assert stamp==j['stamp']
        return j
    p=idx[3]
    rate=read(DIR/f'fit{p}.json')['fits']['mixed']['rate']
    obj={}
    def add(k,j,d):
        obj[k]=ratio_rows(E+e+d,z*np.exp(2*j))
    for k,i in [('short',1),('mixed',3)]:
        add(k,U[:,:,i],M[:,:,i,i])
    add('raw',*unshrink(U[:,:,3],M[:,:,3,3],rate))
    def test(spec,suffix):
        for tag in ['log','scalar','ritz']:
            c=np.array(spec[tag]['c'])
            if tag=='ritz':
                r=1+(f-1)@c
                v=np.log(r)
                g=f*c/r[:,:,None]
                d=np.einsum('mti,mtij,mtj->mt',g,M,g)
            else:
                v=U@c
                d=(M@c)@c
                assert abs(v).max()<.900000001
            add(tag+suffix,v,d)
    params=model['jobs'][p]
    test(dict(log=params['log'],scalar=params['scalar'],ritz=ritz['jobs'][p]['full']),'')
    if rs==31:
        test(params['holdout'][idx[2]],'Out')
    forms={k:{k:1} for k in obj}
    for k in ['short','raw','mixed','scalar','ritz']:
        forms['logVs'+k.capitalize()]={k:1,'log':-1}
    forms.update(rawVsMixed=dict(mixed=1,raw=-1),scalarVsMixed=dict(mixed=1,scalar=-1))
    if rs==31:
        forms.update(heldLog=dict(mixed=1,logOut=-1),heldRitz=dict(mixed=1,ritzOut=-1),
                     heldScalar=dict(mixed=1,scalarOut=-1))
    d=enrich(obj,forms,time.monotonic()-start)
    for tag in ['short','mixed']:
        eq(d['stats'][tag]['value'],stat['stats'][tag]['value'])
    eq(d['stats']['ritz']['value'],read(DIR/f'ritz{key}.json')['stats']['full']['value'])
    if p=='C':
        eq(d['stats']['rawVsMixed']['value'],[0.,0.])
    out=dict(key=key,stamp=stamp,seconds=time.monotonic()-start,
             peakKiB=resource.getrusage(0).ru_maxrss,**d)
    compact(file,out)
    return out


def study(rs,reps):
    model=read(DIR/'logFit.json')
    ritz=read(DIR/'ritzFit.json')
    assert model['script']==sha(Path(__file__)) and model['ritz']==sha(DIR/'ritzFit.json')
    for spec in model['jobs'].values():
        for k,h in spec['sources'].items():
            assert sha(DIR/f'contrast{k}.json')==h
    res={}
    for idx in cases(rs,reps):
        res.setdefault(idx[0],{})[idx[1:]]=run(rs,idx,model,ritz)
    out={}
    for n,j in res.items():
        v=heldout(j) if rs==31 else panels(j)
        out[n]=dict(panels=v,diagnostics=quality(j,'log'),seconds=sum(u['seconds'] for u in j.values()),
             peakKiB=max(u['peakKiB'] for u in j.values()))
        for p in ['G','C','gap']:
            print(n,p,*(v['all'][p][k]['value'] for k in ('log','logVsShort','logVsMixed','logVsRitz')))
    compact(DIR/(f'log{rs}_'+''.join(map(str,reps))+'.json'),out)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('op',choices=['fit','study'])
    ap.add_argument('rs',nargs='?',type=int,choices=[31,32])
    ap.add_argument('rep',type=int,nargs='*')
    args=ap.parse_args()
    guard(args.rep)
    if args.op=='fit':
        fit()
    else:
        assert args.rs and (args.rs==32)==bool(args.rep)
        study(args.rs,args.rep)
