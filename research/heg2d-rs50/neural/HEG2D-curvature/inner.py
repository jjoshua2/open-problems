# SPDX-License-Identifier: Apache-2.0
"""Pair the 26-electron comparisons before and after the inner compact map."""
import numpy as np
from pathlib import Path
import sys,json
from analyze import stats,contrast,unpack,ref,P,C
from adapt import response

def generate(label):
    from extract import chunk,B
    a=np.load(B/f'state{label}.npz')
    ids=np.arange(9600).reshape(24,400)[:,5::10].ravel()
    data=[a[k][ids].copy() for k in ('x','u','v','e','log')]
    parts=[chunk(26,13,50,50*np.sqrt(np.pi*26),1.,*(x[i:i+32] for x in data),i==0,True)
           for i in range(0,len(ids),32)]
    z=np.vstack(parts).reshape(24,40,119)
    assert np.isfinite(z).all()
    Path('before').mkdir(exist_ok=True)
    np.savez_compressed('before/'+label+'.npz',z=z)
def run(label):
    out={}
    deltas=[]
    for dirname in ['before','duration']:
        row=unpack(np.load(dirname+'/'+label+'.npz')['z'])
        a,b=stats(row,2*P+6*C),stats(row,ref)
        out[dirname]=dict(change=contrast(a,b).tolist(),overlap=[a[3],b[3]],slope=response(row)[0])
        deltas.append([x-y for x,y in zip(a[:3],b[:3])]+[0.,0.,0.])
    out['after_minus_before']=contrast(deltas[1],deltas[0])[:2].tolist()
    return out
if __name__=='__main__':
    keys=['648221','648222']
    if '--generate' in sys.argv:
        for s in keys:generate(s)
    d={s:run(s) for s in keys}
    path=Path('inner.json')
    if '--write' in sys.argv:path.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    else:
        saved=json.loads(path.read_text())
        for s,r in d.items():
            for k in ('before','duration'):
                for name,x in r[k].items():np.testing.assert_allclose(x,saved[s][k][name],atol=1.e-8,rtol=0)
            np.testing.assert_allclose(r['after_minus_before'],saved[s]['after_minus_before'],atol=1.e-8,rtol=0)
    print(d)
