# SPDX-License-Identifier: Apache-2.0
"""Evaluate compression on the neural state, including the inverse-map integration weight."""
import jax
jax.config.update('jax_enable_x64',True)
from generate import features,fields
from report import save,terms,np
from state26 import build
L=50*np.sqrt(26*np.pi)
instance=dict(model='HEG2D',lattice='square',params=dict(rs=50,N_up=13,N_dn=13))
def test(key):
    p=dict(np.load('../bf2_frozen.npz'))
    if key=='zero':p['p'][16]=0.
    x=np.load(key+'.npz')['probes'][:,0,:52].reshape(-1,26,2).copy()
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,26,2)
    model=jax.jit(build(instance))
    v=np.concatenate([np.asarray(model(p,z.reshape(-1,52)*L)[1]) for z in np.split(y,len(c))])
    f=features(y,L,50.)[0]
    ld=np.zeros(len(y))
    bound=0.
    for _ in range(8):
        g,H=fields(y,np.zeros((len(y),52)),1.)[2:4]
        sg,d=np.linalg.slogdet(np.eye(52)+H/8)
        assert np.all(sg==1)
        bound=max(bound,np.linalg.norm(H,ord=1,axis=2).max()/8)
        ld+=d
        y+=g.reshape(y.shape)/8
    out={}
    for name,a in dict(terms('26_P_13_13_50'),start=np.zeros(8)).items():
        val=(2*(v+f@a)+(ld if name!='start' else 0)).reshape(len(c),-1)
        out[name]=float((val-val[:1]+52*np.log(c[:,None]))[1:].max())
    print(key,out,'bound',bound)
    return dict(maxima=out,step_norm=bound)
if __name__=='__main__':save('stress26.json',{k:test(k) for k in ['cap','zero']})
