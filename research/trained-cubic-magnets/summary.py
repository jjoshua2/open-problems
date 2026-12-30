"""Recompute paired effects from the archived per-chain totals. No refitting."""
from pathlib import Path
import numpy as np
import json,sys
def effect(stage,n,arm,raw=False):
    z=np.asarray(stage['arms'][str(arm)]['chains'])
    assert z.shape==(24,7)
    t=np.vstack([z.sum(0),z.sum(0)-z])
    return (t[:,6 if raw else 4]/t[:,5]-t[:,0]/t[:,1])*1e6/n
def contrast(data,a,b=None,raw=False):
    n=data['n']
    stats=[]
    for stage in data['stages'][1:]:
        u=effect(stage,n,a,raw)
        if b: u-=effect(stage,n,b,raw)
        stats.append((u[0],23*u[1:].var()))
    return [sum(v for v,w in stats)/2,sum(w for v,w in stats)**.5/2]
def main(n):
    fit=json.loads(Path(f'result{n}.json').read_text())
    audit=json.loads(Path(f'audit{n}.json').read_text())
    assert sorted(stage['seed'] for stage in fit['stages'])==[810000+100*n+i for i in range(3)]
    for i in [1,2,3]:
        ref=audit['result'][str(i)]
        np.testing.assert_allclose(contrast(fit,i,3),ref['vs3'],atol=1.e-7)
        np.testing.assert_allclose(contrast(fit,i),[ref['estimate'][0],ref['se'][0]],atol=1.e-7)
        print(n,i,'vs K2',contrast(fit,i),'raw',contrast(fit,i,raw=True),'vs K3',contrast(fit,i,3))
    print(n,'combined vs basic',contrast(fit,2,1))
if __name__=='__main__':
    for n in (64,96): main(n)
