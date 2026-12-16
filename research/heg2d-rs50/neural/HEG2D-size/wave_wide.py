# SPDX-License-Identifier: Apache-2.0
"""Retrospective shape optimization. The original test intervals are unchanged."""
import numpy as np
from scipy.optimize import minimize_scalar,minimize
from base import *
import wave_score as ws, wave_bank as wb, wave_check as wc, mode_bank as mb, spin_edge as se
from replay import read
import check_action as ca
import sys

def extend(name):
    root=read('wave_results/'+name)
    a=mb.read(name)
    b=mb.basepoint(name)
    b[0]=1
    def fit(y,d):
        def energy(t):
            v=b.copy()
            v[2]=d
            v[1]=t
            z=mb.evaluate(y,v)
            return np.sum(weights(z[:,:,0])*z[:,:,1])
        res=minimize_scalar(energy,bounds=(-1.6,1.6),method='bounded',options={'xatol':1e-7})
        assert res.success and res.fun<min(energy(t) for t in np.linspace(-1.6,1.6,33))+1.e-7
        return res.x
    def estimate(y):
        x,z=fit(y,0),fit(y,1)
        return np.array([x,z,x-z])
    c=estimate(a)
    jk=np.array([estimate(np.delete(a,i,0)) for i in range(24)])
    err=jk.std(0,ddof=1)*23/np.sqrt(24)
    opt=b.copy()
    opt[1]=c[0]
    old=b.copy()
    old[1:3]=[c[1],1]
    tag=ws.vecs(name,root['best'])[root['tag']]
    z={j:mb.evaluate(a,v) for j,v in [('wide',opt),('other',old),('rule',tag)]}
    arms={j:ws.pj.describe(v) for j,v in z.items()}
    return dict(optimum=np.column_stack([c,err]),arms=arms,
        gain=ws.pair(z['wide'],z['rule'],arms,'wide','rule'),
        valid=bool(all(v['ok'] for v in arms.values()) and max(abs(c[:2]))<1.599))

def scan(name):
    a=mb.read(name)
    d=read('wave_results/'+name)
    v=ws.vecs(name,d['best'])
    t=mb.basepoint(name)
    t[0]=1.
    def vec(x):return t+np.array([0,x[0],0,*x[1:]])
    def cost(x):
        z=mb.evaluate(a,vec(x))
        return np.sum(weights(z[:,:,0])*z[:,:,1])
    opt=minimize(cost,[d['best']['normal'][0],0.,0.],method='BFGS',options={'eps':1.e-6,'gtol':.0005})
    z=mb.evaluate(a,vec(opt.x))
    y=mb.evaluate(a,v['optimal'])
    return dict(vector=vec(opt.x),converged=bool(opt.success),retrospective=ws.pj.plasma.record(z,y),
                alternative_projection=ws.ds.paper(*ws.ds.input_model(name)))

def stress(name,data):
    out={}
    if name in ws.dev:out['fit']=np.array(data['vector'])
    else:
        for i in (0,1):
            for j in (-1.6,1.6):out[f'edge{i}_{j}']=np.array([1,j,i,0,0])
    vec=np.stack(list(out.values()))
    def extra(x,k):
        f,g,_=mb.changes(x,k,mb.norm_change(name))
        return f@vec.T
    if name in se.test:
        p=se.params()
        add=np.stack(list(p.values()))
        out.update(p)
    # The first three slots duplicate the origin. Slot 3 is checked by JAX.
    labels=['base0','base1','base2','check']+list(out)
    def shifts(x,k):
        f,g,_=mb.changes(x,k,mb.norm_change(name))
        m=np.zeros((4,5))
        m[3]=[1,1/3,0,0,0]
        vals=[f@m.T,f@vec.T]
        if name in se.test:vals.append(se.features(name,x,k)[0]@add.T)
        return np.column_stack(vals),g@m.T
    act=ca.act
    old=act.dev,act.which,act.shifts,ca.load
    try:
        if name in mb.crossed.cases:ca.load=mb.crossed.load
        act.dev={}
        act.which=lambda k:labels
        act.shifts=shifts
        return ca.screen(name)
    finally:act.dev,act.which,act.shifts,ca.load=old

def report():
    out={}
    for name in ws.allnames:
        out[name]=scan(name) if name in ws.dev else extend(name)
        if name not in ws.dev:print(name,out[name]['optimum'],out[name]['valid'],out[name]['gain']['value'],flush=True)
    return out

if __name__=='__main__':
    with wb.convention():
        if '--checks' in sys.argv:
            a=read('wide_results')
            save('wide_checks.json',{n:stress(n,a[n]) for n in ws.allnames})
        else:save('wide_results.json',report())
