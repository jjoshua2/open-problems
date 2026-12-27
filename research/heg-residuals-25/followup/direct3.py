"""Sample the fixed radial3.py state with its own amplitude. Compare to #51 in reverse."""
from pathlib import Path
import sys, json, hashlib
import numpy as np
from transfer3 import Q,A,K,MODEL,features
from closure3 import L,ks
from paired import pool
from basis2 import changes
from reverse import sample,assess,OUT
import par, par51

INST = json.loads(Path('51/instance.json').read_text())
assert INST['instance_id']=='HEG3D/sc_14_P_7_7_40'
assert hashlib.sha256(Path('51/params.npz').read_bytes()).hexdigest()=='b8724732e5c92b88d6f43679e9be127ac74e4df1d0433131996437cbe23f8978'
assert hashlib.sha256(Path('51/state.py').read_bytes()).hexdigest()=='2c1fcb182196e1e482e865620157895e7946731906a55af6ded4f195f2540ca1'
SEEDS = [510280,510281]
SPEC = json.loads(MODEL.read_text())['models']['both']
weights = np.array(SPEC['coef'])
grid = np.zeros((2,6,6,6))
for q,a in zip(Q,A@weights[2:].reshape(2,-1).T):
    grid[:,abs(q[0]),abs(q[1]),abs(q[2])] += a/14
tri = [ks[k] for k in ('ccc_4_6_6','ccc_8_8_8')]
vec = np.unique(np.concatenate(tri).reshape(-1,3),axis=0)
index = {tuple(v):i for i,v in enumerate(vec)}
lookup = [np.array([[index[tuple(v)] for v in row] for row in triad]) for triad in tri]


def parent():
    sys.path.insert(0,str(Path('51').resolve()))
    import state
    p,lib = par51.prepare(INST,dict(np.load('51/params.npz')),state)
    return par.Kern(lib,p,42)


def amplitude(x):
    pos = x.reshape(-1,14,3)*(2*np.pi/L)
    arg = pos[...,None]*np.arange(6)
    z = np.concatenate([np.cos(arg),np.sin(arg)],axis=3)
    xy = (z[:,:,0,:,None]*z[:,:,1,None,:]).reshape(len(x),14,144)
    up = xy[:,:7].swapaxes(1,2) @ z[:,:7,2]
    down = xy[:,7:].swapaxes(1,2) @ z[:,7:,2]
    y = np.stack([up+down,up-down],axis=1).reshape(len(x),2,2,6,2,6,2,6)
    total = ((y*y).sum(axis=(2,4,6))*grid).sum(axis=(1,2,3,4)) - SPEC['center']
    phase = pos @ vec.T
    rho = np.cos(phase).sum(1)+1j*np.sin(phase).sum(1)
    for coef,idx in zip(weights,lookup):
        r = rho[:,idx]
        total += coef*(r.prod(2).real-(abs(r)**2).sum(2)+28.).mean(1)/14**1.5
    return np.tanh(total)


def parts(x):
    return changes(*features(x),SPEC)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='pool':
            runs = [assess(s,51) for s in SEEDS]
            result = dict(seeds=SEEDS,draws=sum(r['draws']*r['chains'] for r in runs),pooled=pool(runs),
                          absolute_mean=np.mean([r['candidate_mean'] for r in runs]),
                          absolute_se=np.linalg.norm([r['candidate_se'] for r in runs])/len(runs))
            (OUT/'direct3.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        else:
            seed = int(arg)
            sample(seed,seeds=SEEDS,log_fn=amplitude,parts_fn=parts,
                   pr=51,load_parent=parent,inst=INST,length=L,draws=1024)
            assess(seed,51)
