# SPDX-License-Identifier: Apache-2.0
"""Paired scores, shape response, direct costs and estimator checks."""
import sys, numpy as np
from pathlib import Path
from base import save,box
from replay import read
import wave_forecast as wf, wave_bank as wb, projected as pj, corner_change as cc
import inspect_shape as ds, wave_trials as wt, mode_bank as mb, size_eval
from audit import diag
dev=ds.names
allnames=dev+list(wf.keys)
converted=set(dev[:10]+['test45p','test10p'])

def scalar(name):
    k=mb.cases[name][1]
    tag='neutral' if name in converted else 'flat'
    g=wf.gr.project(k)
    return tag,g[tag][0]

def vecs(name,best):
    k=mb.cases[name][1]
    b=mb.basepoint(name)
    tag,lam=scalar(name)
    def vec(t):return b+np.insert(t,2,0.)
    out={'normal':b,'third':vec([1.,1/3,0.,0.]),'neutral':vec([1.,0.,.25,0.]),
         'flat':vec([1.,0.,.25,-1/48]),'projected':vec([1.,lam,0.,0.]),
         'optimal':vec([1.,best['normal'][0],0.,0.])}
    if name in dev:
        for j,v in wt.models(k).items():
            if j not in ['third','two','spin']:out['scan_'+j]=vec(np.asarray(v,float))
    return out

def pair(y,z,arms,j,l):
    d=diag([y,z],{0:1,1:-1})
    d['ok']=bool(pj.valid(d) and arms[j]['ok'] and arms[l]['ok'])
    return d

def score(name):
    folder,k=mb.cases[name]
    fresh=name in wf.keys
    tag,lam=scalar(name)
    data=mb.read(name)
    if fresh:
        best=pj.optimal(data,np.zeros(5),np.eye(5)[2])
    else:best=read('projected/'+name)['optimum']
    vec=vecs(name,best)
    z={j:mb.evaluate(data,v) for j,v in vec.items()}
    raw=np.load(Path(folder,k+'_arms.npz'))['z']
    z['base']=raw[0]
    if fresh:z['doubled_optimal']=mb.evaluate(data,np.array([1.,best['doubled'][0],1.,0.,0.]))
    arms={j:pj.describe(y) for j,y in z.items()}
    other='flat' if tag=='neutral' else 'neutral'
    refs=['third','normal','base','optimal','projected',other]
    gains={j:pair(z[j],z[tag],arms,j,tag) for j in refs}
    vs_third={j:pair(z['third'],z[j],arms,'third',j) for j in vec if j!='third'}
    d=dict(cell=k,tag=tag,lambda_pred=lam,best=best,arms=arms,gains=gains,vs_third=vs_third)
    if fresh:
        direct=size_eval.measure(k,raw,folder,wf.file(k))
        direct.pop('forecast_z')
        old=cc.ft.tests
        try:
            cc.ft.tests=wf.keys
            costs=cc.assess(name)
        finally:cc.ft.tests=old
        d.update(direct=direct,costs=costs)
        pred=wf.forecast(name)
        a=costs['delta']
        def point(actual,forecast,tol,ok):
            return dict(actual=actual,forecast=forecast,tolerance=tol,ok=bool(ok),
                        result='reject' if not ok else ('pass' if abs(actual-forecast)<=tol else 'miss'))
        basic=not direct['flags']
        norm=abs(best['normal'][0])<.999 and arms['optimal']['ok']
        two=norm and abs(best['doubled'][0])<.999 and arms['doubled_optimal']['ok']
        tests=dict(scalar=point(best['normal'][0],lam,.15,basic and norm),
                   shift=point(best['shift'][0],pred['shift'],.10,basic and two))
        for label in ['interaction','power']:
            tests[label]=point(direct['interaction'][0],pred[label],3,basic and costs['normal']['ok'])
        for i,j in enumerate(cc.dp.labels[:3]):
            f=pred['cost_change'][i]
            tests['delta_'+j]=point(a[j]['value'][0],f,3 if i==2 else max(2,.2*abs(f)),basic and a['ok'])
        g=gains['third']
        tests['gain']='reject' if not (basic and g['ok']) else ('pass' if g['value'][0]>0 else 'miss')
        d['tests']=tests
    print(name,tag,np.round([lam,*best['normal']],3),*[np.round(gains[j]['value'],2) for j in ['third','optimal','projected',other]],
          [j for j in refs if not gains[j]['ok']],round(float(arms[tag]['ess']),3),flush=True)
    return d

if __name__=='__main__':
    Path('wave_results').mkdir(exist_ok=True)
    with wb.convention():
        for name in sys.argv[1:] or allnames:save('wave_results/'+name+'.json',score(name))
