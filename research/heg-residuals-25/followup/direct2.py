"""Sample the new frozen primary itself, then recover #39 by reversing its multiplier."""
from pathlib import Path
import json
import sys
import numpy as np
import basis2
import reverse
from emit import compile_terms
from paired import pool

SEEDS = [390270,390271]
MODEL = json.loads(Path("followup/models.json").read_text())["models"]["primary"]
offset,w,tri,b = compile_terms(MODEL)
weights = np.array(w)
i,j = np.abs(tri).transpose(2,0,1)
si,sj = np.sign(tri).transpose(2,0,1)


def amplitude(x):
    r = x.reshape(-1,21,2)*(2*np.pi/basis2.L)
    z = r[:,:,:,None]*np.arange(13)
    p = np.concatenate((np.cos(z),np.sin(z)),axis=3)
    y = p[:,:,0].swapaxes(1,2) @ p[:,:,1]
    power = (y*y).reshape(-1,2,13,2,13).sum(axis=(1,3))
    t = offset + (power*weights).sum(axis=(1,2))
    real = y[:,i,j]-si*sj*y[:,i+13,j+13]
    imag = si*y[:,i+13,j]+sj*y[:,i,j+13]
    return np.tanh(t+(real+1j*imag).prod(2).real @ b)


def parts(x):
    return basis2.changes(*basis2.features(x),MODEL)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='pool':
            runs = [reverse.assess(s) for s in SEEDS]
            result = dict(seeds=SEEDS,draws=sum(r['draws']*r['chains'] for r in runs),
                          pooled=pool(runs),
                          absolute_mean=np.mean([r['candidate_mean'] for r in runs]),
                          absolute_se=np.linalg.norm([r['candidate_se'] for r in runs])/len(runs))
            (reverse.OUT/'direct2.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        else:
            seed = int(arg)
            reverse.sample(seed,seeds=SEEDS,log_fn=amplitude,parts_fn=parts)
            reverse.assess(seed)
