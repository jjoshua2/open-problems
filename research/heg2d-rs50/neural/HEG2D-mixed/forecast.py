# SPDX-License-Identifier: Apache-2.0
"""Develop only on the 14 previously observed plain cells."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

src = Path('../HEG2D-response')
keys = ['map', 'amplitude', 'interaction', 'both']
old = [json.loads((src/f).read_text()) for f in ('scaling_check.json','size.json')]
targets = ['21_P_21_0_40','42_P_21_21_5','42_P_21_21_1','21_P_21_0_15','26_P_13_13_15']


def dims(k):
    n,_,up,dn,r = k.split('_')
    return int(n),int(r),int(int(dn)==0)


def predict(train,target,mode):
    # Both halves, equal weight by system. Normalize to the scale of the interaction.
    def design(k):
        n,r,s = dims(k)
        x = (10/r)**.5
        return {'density':[1,x], 'spin':[1,x,s,s*x],
                'shell':[1,x,s,s*x,26/n]}[mode]
    def scale(k):
        return 150*(10/dims(k)[1])**(4/3)
    a = [design(k) for k in train]
    y = [np.mean([[v[k][j][0] for j in keys[:2]] for v in old],axis=0)/scale(k) for k in train]
    m,b = design(target) @ np.linalg.lstsq(a,y,rcond=None)[0] * scale(target)
    i = scale(target)
    return np.array([m,b,i,m+b+i])


def laws(train,k):
    r = dims(k)[1]
    x = np.array([10/dims(t)[1] for t in train])
    obs = np.array([[v[t]['interaction'] for v in old] for t in train])
    y = obs[:,:,0].mean(1)
    err = np.linalg.norm(obs[:,:,1],axis=1)/2
    out = {}
    for p in [1,4/3,1.5]:
        f = x**p
        c = np.sum(f*y/err**2)/np.sum((f/err)**2)
        out[str(p)] = [c*(10/r)**p,c]
    for name in ['power','screen']:
        def model(z,a,b):
            return a*z**b if name=='power' else a*z**1.5/(1+b*np.sqrt(z))
        fit = least_squares(lambda u:(model(x,*u)-y)/err,[150.,1.],bounds=(0,np.inf))
        out[name] = [model(10/r,*fit.x), *fit.x]
    return out


if __name__=='__main__':
    train=list(old[0])
    predictions={k:{**{m:predict(train,k,m).tolist() for m in ['density','spin','shell']},
                    'I':laws(train,k)} for k in targets}
    print(json.dumps(predictions,indent=2))
