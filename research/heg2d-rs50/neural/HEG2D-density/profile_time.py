# SPDX-License-Identifier: Apache-2.0
"""Evaluate arbitrary pair and squared-displacement multipliers without new samples."""
from pathlib import Path
import json,sys
import numpy as np
from replay import measure,compare

def evaluate(z,a,b):
    l,e,p,q,m,n,u,v,w=z.transpose(2,0,1)
    return np.stack((l+2*(a*p+b*q),e+m*a+n*b+u*a*a+v*a*b+w*b*b),axis=-1)

def run(file):
    d=np.load(file)
    z=d['poly']
    assert z.shape==(32,40,9)
    ref=np.load(Path('series')/file.name)
    assert str(ref['sha'])==str(d['sha']) and int(d['seed'])==int(ref['seed'])
    r=int(file.stem.split('_')[-1])/50
    def get(a,b):
        y=evaluate(z,a,b)
        return measure(y[:,:,0],y[:,:,1])
    pred=get(1.,1.)
    fixed=r**(-1.5)
    cases=dict(fixed_pair=(fixed,1.),fixed_square=(1.,1/fixed),
               fixed_both=(fixed,1/fixed),drop_square=(1.,0.),drop_pair=(0.,1.))
    for alpha in (1.,1.25,1.75,2.):
        a=r**(alpha-1.5)
        cases[f'power{alpha}']=(a,1/a)
    out={}
    for k,args in cases.items():
        value=get(*args)
        out[k]=[ *compare(value,pred),float(value[3])]
    out['predicted_overlap']=float(pred[3])
    return out

if __name__=='__main__':
    data={p.stem:run(p) for p in sorted(Path('profile').glob('*.npz'))}
    assert len(data)==5
    for k in next(iter(data.values())):
        if k!='predicted_overlap': print(k,*['%+.2f(%.2f)'%tuple(d[k][:2]) for d in data.values()])
    path=Path('profile.json')
    if '--write' in sys.argv:path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    else:
        saved=json.loads(path.read_text())
        assert saved.keys()==data.keys()
        for s,d in data.items():
            for k,v in d.items():np.testing.assert_allclose(v,saved[s][k],rtol=0,atol=1.e-8)
