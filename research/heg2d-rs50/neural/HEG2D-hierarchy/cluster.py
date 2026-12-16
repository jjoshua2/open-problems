# SPDX-License-Identifier: Apache-2.0
"""Stress test the complete SJB trials, including the change of integration measure."""
from generate import features,dims,fields,T
from compact import simple
from results import replicas
from transfer import coeff,test,save
import numpy as np,os
from pathlib import Path
def cap(w,B=4.):
    v=np.maximum(0.,w-B)
    return np.minimum(w,B)+v/np.sqrt(1+(v/B)**2)

def sjb(x,label,params=None,components=False):
    n,rs,L=dims(label)
    up=int(label.split('_')[2])
    own=Path(f'models/{label}/params.npz')
    a=params if params is not None else np.load(own if own.exists() else T/'states'/('square_'+label)/'params.npz')
    i,j=np.triu_indices(n,1)
    d=x[:,i]-x[:,j]
    d-=np.rint(d)
    r=np.linalg.norm(d,axis=-1)*L
    same=(i<up)==(j<up)
    cut=L/2.
    def poly(k):
        z=[]
        for tag,g in [('par',1/3),('anti',1.)]:
            c=a[k+'_'+tag]
            if k=='u':c=np.insert(c,1,3*c[0]/cut-g/cut**3)
            z.append(np.polynomial.polynomial.polyval(r,c))
        return np.minimum(r-cut,0.)**3*np.where(same,z[0],z[1])
    result=poly('u').sum(1)
    y=x.copy()
    shift=poly('eta')[:,:,None]*d
    for l in range(len(x)):
        np.add.at(y[l],i,shift[l])
        np.add.at(y[l],j,-shift[l])
    modes=np.array([(a,b) for a in range(-8,9) for b in range(-8,9)])
    sq=(modes*modes).sum(1)
    for m,(c,l) in enumerate(zip(a['p'],[1,2,4,5,8,9,10,13])):
        phase=2*np.pi*(x@modes[sq==l].T)
        result+=.5*c*(np.abs(np.exp(1j*phase).sum(1))**2-n).sum(1)
        if 'ps' in a:
            spin=np.where(np.arange(n)<up,1.,-1.)
            result+=.5*a['ps'][m]*(np.abs((np.exp(1j*phase)*spin[None,:,None]).sum(1))**2-n).sum(1)
    if 'w' in a:result+=.5*a['w'].item()*L**2*((y-x)**2).sum((1,2))
    if 'nn_w' in a:
        sep=n*np.sum(np.sin(np.pi*d)**2,axis=2)/np.pi**2
        f=.5*np.exp(-.5*((sep[...,None]-[.18,.55,1.05,1.8,3.,5.])/[.23,.34,.50,.75,1.1,1.6])**2)
        q=np.zeros((len(x),n,12))
        for z in range(len(x)):
            for mask,sl in [(same,slice(0,6)),(~same,slice(6,12))]:
                for idx in [i,j]:np.add.at(q[z,:,sl],idx[mask],f[z,mask])
        result+=(np.tanh(q@a['nn_w']+a['nn_b'])@a['nn_a']).sum(1)
    for z in (y[:,:up],y[:,up:]):
        size=z.shape[1]
        if not size:continue
        # Complex plane waves differ from real closed shells by a constant.
        mat=np.exp(2j*np.pi*(z@modes[np.argsort(sq)[:size]].T))
        result+=np.linalg.slogdet(mat)[1]
    if components:return result,.5*float(a["w"].item() if "w" in a else 0.)*L**2*((y-x)**2).sum(2)
    return result
def probe(label,models):
    n,rs,L=dims(label)
    if Path('models',label).exists():
        x=np.load('archive/'+label+'.npz')['point'][:,2:2*n+2].reshape(4,n,2)
    else:
        x=np.load(Path(os.environ['S'])/'fixtures'/f'{label}.npz')['x']
    scales=np.array([1.,.8,.55,.4,.3,.22,.16,.12,.08,.04])
    y=(.5+(x[None]-.5)*scales[:,None,None,None]).reshape(-1,n,2).copy()
    F=features(y,L,rs)[0]
    base,w=sjb(y,label,components=True)
    ld=np.zeros(len(y))
    radius=0.
    for _ in range(8):
        g,H=fields(y,np.zeros((len(y),2*n)),n/26)[2:4]
        sign,det=np.linalg.slogdet(np.eye(2*n)+H/8)
        radius=max(radius,float(np.linalg.norm(H,axis=2,ord=1).max()/8))
        assert np.all(sign==1)
        ld+=det
        y+=g.reshape(y.shape)/8
    data=dict(scales=scales.tolist(),step_bound_on_probes=radius)
    for k,a in dict(models,capped_simple=simple,baseline=np.zeros_like(simple)).items():
        v=(base+F@a+((cap(w)-w).sum(1) if k=="capped_simple" else 0.)).reshape(-1,len(x))
        change=v-v[0]
        measure=2*change+ld.reshape(v.shape)-ld[:len(x)]
        data[k]=dict(log_amp_change=change.tolist(),log_mass_change=measure.tolist(),log_volume_adjusted=(measure+2*n*np.log(scales[:,None])).tolist())
    return data
if __name__=='__main__':
    earlier=['37_P_37_0_40','37_P_37_0_75','42_P_21_21_50']
    results={s:probe(s,dict(coeff,simple=simple,past_mix=coeff['reference']+.7101342032039146*(coeff['rounded']-coeff['reference']))) for s in test+replicas+earlier}
    for s,r in results.items():
        print(s,*[(k,round(np.max(r[k]['log_amp_change'][1:]),2),round(np.max(r[k]['log_mass_change'][1:]),2)) for k in ('rounded','simple','capped_simple')])
    save('clusters.json',results)
