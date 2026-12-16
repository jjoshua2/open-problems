# SPDX-License-Identifier: Apache-2.0
"""Neural amplitude and nodal readouts with explicit Fourier shell optimization."""
import numpy as np
from pathlib import Path
import json,sys
from sample26 import params,wave,nb,nn,b,L,prange,njit
from energy26 import field,capped
import bf_features as bf
folder=Path('first')
def save(name,x):
    (folder/(name+'.json')).write_text(json.dumps(x,indent=1,default=lambda v:v.tolist(),allow_nan=False)+'\n')
def initial(label,seed=881):
    u,c,p,w,bb,a,bc,k=params()
    rng=np.random.default_rng(seed)
    if label!='warm':
        w=rng.normal(0,.7/np.sqrt(12),w.shape)
        bb=rng.normal(0,.5,bb.shape)
        a[:]=0
        bc[:]=0
    d=np.array([1,2,4,5,8,9,10,13.])
    g=-.3195446656*(50/30)**1.5*np.exp(-np.pi*d/26)/26
    if label=='zero':p[:8]=0
    if label=='gauss':p[:8]=g
    if label=='add':p[:8]+=g
    return (u,c,p,w,bb,a,bc,k)
@njit(cache=True,parallel=True)
def logs(x,par):
    v=np.empty(len(x))
    for i in prange(len(x)):v[i]=wave(x[i],par,1.,4.)[1]
    return v
def pressure(par,x):
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=.5+scales[:,None,None,None]*(x[:8]-.5)
    v=2*logs(y.reshape(-1,26,2),par).reshape(-1,8)
    return (v[1:]-v[:1]+52*np.log(scales[1:,None])).max()
def points():
    return np.load('adjust/new50.npz')['data'][:,:,:52].reshape(-1,26,2).copy()
if __name__=='__main__':
    x=points()[::6]
    base=logs(x,initial('warm'))
    for tag in ['warm','zero','gauss','prior','add']:
        p=initial(tag)
        v=logs(x,p)-base
        print(tag,pressure(p,x),v.std(),np.ptp(v),flush=True)
