# SPDX-License-Identifier: Apache-2.0
"""Finite compression rejection test on squared physical density with volume."""
from kernel35 import *
from shell_control import split
from arms import cusps,variants
import jax
jax.config.update('jax_enable_x64',True)
from state_capped import build

def test_pressure(k,extra_shifts=None):
    n,r,up,L=box(k)
    root=old if k in development else Path('.')
    inst=json.loads((root/'instances'/(k+'.json')).read_text())
    raw=raw_data(k)['rows'][:8,0]
    start=positions(raw,n)[0]
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    x=(.5+c[:,None,None,None]*(start[None]-.5)).reshape(-1,n,2)
    base=np.asarray(jax.jit(build(inst))(params(k),x.reshape(len(x),-1)*L)[1])
    out={}
    def screen(name,b):
        z=(2*base+b).reshape(len(c),-1)
        v=(z-z[:1]+2*n*np.log(c[:,None]))[1:]
        assert np.isfinite(v).all()
        out[name]=v.max()
    screen('start',0)
    f=features(x,L,r)[0][:,ids]
    a=f@spectral
    rec=f@reciprocal(r)
    y=x.copy()
    ld=np.zeros(len(y))
    for j in range(1,9):
        D,H=fields(y,np.zeros_like(x.reshape(len(x),-1)),n/26)[2:4]
        sg,l=np.linalg.slogdet(np.eye(2*n)+H/8)
        assert (sg==1).all()
        ld+=l
        y+=D.reshape(x.shape)/8
        if j in (4,8):
            screen(str(j)+'_half',ld+a)
            screen(str(j)+'_full',ld+2*a)
    fixes=cusps(y,k)[0]-cusps(x,k)[0]
    extra=split(y,k)[0]-split(x,k)[0]
    for label,b in [('rec',rec),('spec',a)]:
        for name,z in zip(variants+['core','shell'],np.hstack([fixes,extra[:,2:]]).T):
            screen(label+'_'+name,ld+2*(b+z))
    if extra_shifts is not None:
        for j,b in enumerate(extra_shifts(x,k)[0].T):
            screen("degree_base_"+str(j),2*b)
            screen("degree_rec_"+str(j),ld+2*(b+rec))
            screen("degree_fix_"+str(j),ld+2*(b+rec+fixes[:,1]))
    if k in new:
        delta0=deltas(x,k)[0]
        for name,b in zip(models,delta0.T):
            screen('base_'+name,2*b)
            screen('rec_alt_'+name,ld+2*(b+rec))
            screen('fixed_alt_'+name,ld+2*(b+rec+fixes[:,1]))
    print(k,max(out.values()),[j for j,v in out.items() if v>=0],flush=True)
    return out

if __name__=='__main__':
    result={}
    for k in development+new+test:
        if not raw_data(k):raise ValueError(k)
        result[k]=test_pressure(k)
        save('pressure.json',result)
