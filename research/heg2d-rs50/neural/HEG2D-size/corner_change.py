# SPDX-License-Identifier: Apache-2.0
"""Paired changes to individual costs at fixed nodes, and new log-density slopes."""
import projected as pj, predict25 as ft, mode_bank as mb, density_path as dp
from base import *
from audit import diag
import forecast_new as fw
import sys

names=pj.converted+list(ft.tests)+pj.controls
folder=Path('cost_change')
folder.mkdir(exist_ok=True)

def make(name):
    orig,k=mb.cases[name]
    n,r,up,L=box(k)
    raw=np.load(Path(orig,k+'.npz'))['rows']
    x=raw.reshape(-1,raw.shape[-1])
    # forecast_new uses a source at 15. Convert source energy units so t cancels.
    f=x.copy()
    t=r/15
    f[:,0]=(x[:,0]-1.e6*x[:,1])*t*t+1.e6*x[:,1]*t
    f[:,1]*=t
    shift=mb.delta_fn({'B':mb.norm_change(name)},np.zeros(8))
    old=fw.shift
    try:
        fw.shift=lambda y,k:tuple(v[...,0] for v in shift(y,k))
        z=np.vstack([fw.batch(k,f[i:i+32],True) for i in range(0,len(x),32)])
    finally:fw.shift=old
    z=z.reshape(24,80,8,2).transpose(2,0,1,3)
    np.testing.assert_allclose(z[7],mb.evaluate(mb.read(name),np.eye(5)[2]),atol=1e-7,rtol=0)
    np.savez_compressed(folder/(name+'.npz'),z=z[1:5])


def slopes(name):
    # Generalize the finite difference energy rescaling in density_path.compute from 30 to r.
    from density_path import terms,tn,moments,mat
    folder,k=mb.cases[name]
    raw=np.load(Path(folder,k+'.npz'))['rows']
    f=raw.reshape(-1,raw.shape[-1])
    p=dict(np.load(Path(folder,'parameters.npz' if folder=='long29' else k+'_model.npz')))
    def directions(x,key):
        return [tuple(y/2 for y in pair) for pair in terms(x,key,p)]
    prev=tn.directions
    try:
        tn.directions=directions
        a=np.vstack([tn.batch(k,f[i:i+32],i==0) for i in range(0,len(f),32)])
    finally:tn.directions=prev
    z=a.reshape(24,80,4,-1)
    test=np.load(Path(folder,k+'_arms.npz'))['z'][1:5]
    np.testing.assert_allclose(z[:,:,:,:2],test.transpose(1,2,0,3),rtol=0,atol=1e-7)
    n,r,up,L=box(k)
    def shifted(h):
        t=np.exp(h)
        def shift(x,key):
            return tuple((np.sqrt(t)-1)*u+(t-np.sqrt(t))*c for u,c in zip(*terms(x,key,p)))
        orig=fw.box,fw.shift
        try:
            fw.box=lambda key:(n,r*t,up,L*t)
            fw.shift=shift
            raw0=f[:32].copy()
            raw0[:,0]=(raw0[:,0]-1e6*raw0[:,1])*(r/15)**2+1e6*(r/15)*raw0[:,1]
            raw0[:,1]*=r/15
            out=fw.batch(k,raw0,True)[:,1:5]
        finally:fw.box,fw.shift=orig
        return mat@np.array([(weights(b[:,0])*b[:,1]).sum() for b in out.transpose(1,0,2)])
    h=1.e-4
    err=abs((shifted(h)-shifted(-h))/(2*h)-moments(a[:32])[1].sum(1)).max()
    assert err<.0003,err
    np.savez_compressed(Path('cost_change',name+'_slope.npz'),z=z,error=err)

def assess(name):
    orig,k=mb.cases[name]
    a=np.load(Path(orig,k+'_arms.npz'))['z'][1:5]
    b=np.load(folder/(name+'.npz'))['z']
    if mb.basepoint(name)[2]:a,b=b,a
    obs={}
    for tag,z,m in [('normal',a,dp.mat),('doubled',b,dp.mat),('delta',np.vstack([a,b]),np.hstack([dp.mat,-dp.mat]))]:
        d={key:diag(z,{i:int(t) for i,t in enumerate(row) if t}) for key,row in zip(dp.labels,m)}
        u=[pj.describe(v) for v in z]
        d['ok']=bool(all(pj.valid(v) for v in d.values()) and all(v['ok'] for v in u))
        d['arms']=u
        obs[tag]=d
    if name in ft.tests:
        q=np.load(folder/(name+'_slope.npz'))
        z=q['z']
        a=dp.projection(z)
        jk=[dp.projection(np.delete(z,i,0)) for i in range(24)]
        obs['tangent']={j:np.column_stack([v,np.std([h[j] for h in jk],axis=0,ddof=1)*23/np.sqrt(24)]) for j,v in a.items()}
        obs['derivative_error']=float(q['error'])
        np.testing.assert_allclose(obs['tangent']['cost'][:,0],[obs['normal'][i]['value'][0] for i in dp.labels],atol=1.e-7)
        print(name,'alpha',obs['tangent']['alpha'].round(3),'ratio slope',obs['tangent']['ratio_slope'].round(3),flush=True)
    print(name,obs['delta']['ok'],np.round([obs['delta'][j]['value'] for j in dp.labels],2).ravel(),np.round([obs['normal'][j]['value'][0] for j in dp.labels],2),flush=True)
    return obs

if __name__=='__main__':
    if '--make' in sys.argv:
        for name in names:
            make(name)
            print(name,'computed',flush=True)
    elif '--slopes' in sys.argv:
        for name in ft.tests:slopes(name)
    else:save('cost_changes.json',{name:assess(name) for name in names})
