# SPDX-License-Identifier: Apache-2.0
"""Probe both sides of a forced pair contact in physical output coordinates."""
from verify_state import build as quarter,adapter,wrap,jax
from kernel35 import *
import smooth_eta

def build(instance):return quarter(instance,smooth_eta.build)

def run(k):
    n,r,up,L=box(k)
    inst=json.loads((old/'instances'/(k+'.json')).read_text())
    raw=raw_data(k)['rows'][:6,0]
    x,u=positions(raw,n)
    p=params(k)
    jax.clear_caches()
    y=x.copy()
    for _ in range(8):
        y+=fields(y,u,n/26)[2].reshape(y.shape)/8
    probes=[]
    ang=np.pi*(.031+np.arange(4)/4)
    dirs=np.column_stack([np.cos(ang),np.sin(ang)])
    h=1.e-4*max(1.,r/5)
    radii=h*np.array([1.,2.,4.,8.])
    cases=[('parallel',1,1,1/3)]
    if up<n:cases.append(('opposite',up,0,1.))
    for _,index,ell,gamma in cases:
        t=np.broadcast_to(L*y,(4,2,4,*x.shape)).copy()
        d=radii[:,None,None,None,None]*np.array([-1.,1.])[None,:,None,None,None]*dirs[None,None,:,None,:]/2
        center=L*y[:,0]
        t[:,:,:,:,0]=center+d
        t[:,:,:,:,index]=center-d
        probes.append(t)
    pts=np.stack(probes).reshape(-1,2*n)
    out={}
    apps=[('original',wrap(inst,adapter(True).build(inst),reciprocal(r))),
          ('radial',quarter(inst)),('smooth',build(inst))]
    for label,app in apps:
        fn=jax.jit(app)
        logs=np.concatenate([np.asarray(fn(p,pts[i:i+48])[1]) for i in range(0,len(pts),48)])
        assert np.isfinite(logs).all()
        out[label]={}
        for (name,idx,ell,gamma),z in zip(cases,logs.reshape(len(cases),4,2,4,len(y))):
            # Even part in the direction removes smooth l=1 terms for unlike spins.
            f=z.mean(1)-ell*np.log(radii[:,None,None])
            m=np.diff(f,axis=0)/np.diff(radii)[:,None,None]
            slope=2*m[:-1]-m[1:]
            error=np.abs(slope[0]-gamma)
            out[label][name]=dict(target=gamma,median=np.median(slope[0]),median_abs_error=np.median(error),
                                  max_abs_error=error.max(),max_refinement=abs(slope[0]-slope[1]).max(),
                                  slopes=slope[0],coarse=slope[1])
            print(k,label,name,np.median(slope[0]),np.median(error),error.max(),flush=True)
    return out

if __name__=='__main__':
    out={}
    for k in [development[0],development[1],development[-1]]:
        out[k]=run(k)
        save('true_cusp.json',out)
