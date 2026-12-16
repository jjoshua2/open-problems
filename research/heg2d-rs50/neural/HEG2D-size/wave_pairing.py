# SPDX-License-Identifier: Apache-2.0
"""Numerical sensitivity of the locked energy difference to common volume probes."""
from wave_block import *
from base import weights
import wave_score as ws, wave_bank as wb, mode_bank as mb
from replay import read
def compare(name):
    k=wf.keys[name]
    n,r,u,L=box(k)
    scale=1.e6/(2*n*L**2)
    op=Flow(n)
    rng=np.random.default_rng(2776+n)
    x,v=positions(np.load(Path(wf.folder,k+'.npz'))['rows'][:,0],n)
    a=mb.read(name)[:,:1]
    root=read('wave_results/'+name)
    vec=ws.vecs(name,root['best'])
    z=np.stack([mb.evaluate(a,vec[j])[:,0] for j in ['third',root['tag']]])
    def energy(t):
        return np.array([weights(row[:,0])@row[:,1] for row in t])
    shift=[]
    for i,(base,score) in enumerate(zip(x,v)):
        point=base.copy()
        g=score.copy()
        y=base.copy()
        q=score.copy()
        eta=delta=0.
        for j in range(8):
            w1,w2=rng.normal(size=(2,len(g)))
            y,q,logw,logder=block_step(op,y,q,w1,w2)
            D,H,T=fields(point[None],g[None],n/26)[2:]
            J=np.eye(2*n)+H[0]/8
            eta+=logw-np.linalg.slogdet(J)[1]
            delta-=scale*(logder-np.trace(np.linalg.solve(J,T[0]/8)))
            point=point+D.reshape(point.shape)/8
            g=J@g
        assert abs(y-point).max()<1.e-8 and abs(q-g).max()<1.e-6
        shift.append([eta,delta])
    shift=np.asarray(shift)
    exact=energy(z)
    probe=energy(z+shift)
    # Leave-one-chain-out perturbations. The small subset is for numerical testing only.
    pert=[]
    for i in range(len(x)):
        v=np.delete(z,i,axis=1)
        d=energy(v+np.delete(shift,i,axis=0))-energy(v)
        pert.append(d[0]-d[1])
    d=probe-exact
    print(name,d,d[0]-d[1],min(pert),max(pert),flush=True)
    return dict(errors=shift,arm_changes=d,contrast_change=d[0]-d[1],loo=[min(pert),max(pert)])
if __name__=='__main__':
    with wb.convention():save('pairing_results.json',{n:compare(n) for n in wf.keys})
