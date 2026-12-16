# SPDX-License-Identifier: Apache-2.0
"""Finite compression screens in preimage coordinates, with full volume corrections."""
import numpy as np,json
from pathlib import Path
from report import save
from generate import fields,features
from draw import densities,rescale,wave
from response import matrix,spectral
from candidate import long
import jax
jax.config.update('jax_enable_x64',True)
from state import adapter

def probe(x,rs,base,coeff):
    n=x.shape[1]
    L=rs*np.sqrt(n*np.pi)
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,n,2)
    start=base(y)
    f=features(y,L,rs)[0][:,[0,1,6,7]]
    ld=np.zeros(len(y))
    norm=0.
    results={}
    for j in range(1,17):
        _,_,g,H,_=fields(y,np.zeros((len(y),2*n)),n/26)
        sg,l=np.linalg.slogdet(np.eye(2*n)+H/8)
        assert np.all(sg==1)
        norm=max(norm,np.linalg.norm(H,ord=1,axis=2).max()/8)
        ld+=l
        y+=g.reshape(y.shape)/8
        for key,(a,angle,s) in coeff.items():
            if j!=round(8*angle):continue
            val=(2*(start[s]+angle*(f@a))+ld).reshape(len(c),len(x))
            results[key]=float(np.max((val-val[:1]+2*n*np.log(c[:,None]))[1:]))
    return dict(maxima=results,max_norm=norm)

def run():
    out={}
    neural=json.loads(Path('neural.json').read_text())
    scan=json.loads(Path("pathscan.json").read_text())
    for rs in densities:
        par=rescale(rs)
        def base(y):
            one=np.array([wave(z,par,1.,4.)[1] for z in y])
            zero=np.array([wave(z,par,0.,4.)[1] for z in y])
            return {s:zero+s*(one-zero) for s in np.arange(5)/4}
        x=np.load(f'archive/n{rs}.npz')['probes'][:8,0,:52].copy().reshape(-1,26,2)
        coef={k:(v['coefficients'],1.,float(k[4:])) for k,v in neural.items() if k.startswith('n'+str(rs))}
        for s in [.5,1.]:
            label=f"n{rs}_{s}"
            coef[label+"_response16"]=(scan[label]["2.0"]["coefficients"],2.,s)
            coef[label+"_fixed16"]=(long,2.,s)
            coef[label+"_old16"]=(spectral,2.,s)
        if rs==50:coef.update(long=(long,2.,1.),short=(spectral,1.,1.),doubled=(spectral,2.,1.))
        out[str(rs)]=probe(x,rs,base,coef)
    for k,r in json.loads(Path('plain.json').read_text()).items():
        n=int(k.split('_')[0])
        x=np.load('archive/'+k+'.npz')['point'][:,2:2+2*n].copy().reshape(-1,n,2)
        inst=json.loads(Path('instances',k+'.json').read_text())
        p=dict(np.load(f'models/{k}/params.npz'))
        m=jax.jit(adapter(True).build(inst))
        def base(y):return {0:np.asarray(m(p,y.reshape(len(y),-1)*5*np.sqrt(n*np.pi))[1])}
        out[k]=probe(x,5,base,{'response':(r['coefficients'],1.,0)})
    print(out)
    return out
if __name__=='__main__':save('stress.json',run())
