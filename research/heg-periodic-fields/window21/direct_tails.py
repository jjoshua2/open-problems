# SPDX-License-Identifier: Apache-2.0
"""Apply the pinned tail diagnostic to the native direct laws, stratify extremes.

Reweighting a guided energy series does not give the requested order statistic.
"""
from pathlib import Path
import hashlib
import json
import os
import sys
import numpy as np

INDEX=Path(os.environ['INDEX'])
sys.path.insert(0,str(INDEX/'verifier'))
from qrec_verify.stats import tails
BASE=Path('window21/data')
D=Path('work/window21')
L=np.sqrt(np.pi*21)
a,b=np.triu_indices(21,1)


def chunk(x,e,g):
    d=tails(e)
    absdev=np.abs(e-np.median(e))
    ordered=np.argsort(absdev)[::-1]
    p=ordered[:int(np.sqrt(e.size))]
    r=x[p][:,a]-x[p][:,b]
    r-=L*np.rint(r/L)
    sep=np.sqrt((r**2).sum(2).min(1))
    d.update(n=len(e),maxDev=absdev[p].max(),var=float(e.var()),top=len(p),
             closest=np.quantile(sep,[0,.25,.5,.75,1]).tolist(),
             gradSquaredPerParticle=np.quantile(g[p],[0,.25,.5,.75,1]).tolist())
    for m in [65,len(p)]:
        close=sep[:m]<.6
        u=e[p[:m]]
        d[str(m)]=dict(close=int(close.sum()),closeShift=float((u[close]-e.mean()).sum()/len(e)),
                       notClose=int((~close).sum()),otherShift=float((u[~close]-e.mean()).sum()/len(e)),
                       g30=int((g[p[:m]]>30).sum()),both=int((close&(g[p[:m]]>30)).sum()),
                       closeSecond=float(((u[close]-e.mean())**2).sum()/len(e)/e.var()))
    return d


def investigate(key):
    z=json.loads((BASE/(key+'.json')).read_text())
    cfg=z['cfg']
    assert not cfg['guide'] and cfg['chains']==64 and cfg['count'] in (1024,2048)
    file=D/(key+'.npz')
    assert hashlib.sha256(file.read_bytes()).hexdigest()==z['bank']
    with np.load(file,allow_pickle=False) as raw:
        assert json.loads(str(raw['meta']))==cfg
        y=raw['rows']
        e=y[:,:,1]
        assert np.max(abs(y[:,:,0]-1))==0
        assert abs(e.mean()-z['stats']['E']['value'][0])<1.e-8
        # Preserve complete chains, balance uniform and perturbed starts per slice.
        x=raw['x']
        parts=[]
        for i in range(0,len(x),65536//cfg['count']):
            k=slice(i,i+65536//cfg['count'])
            parts.append(chunk(x[k].reshape(-1,21,2),e[k].ravel(),y[k,:,4].ravel()))
    print(key,[(round(s['alpha'],3),s['65']['close'],s['65']['g30']) for s in parts])
    return dict(chainsPerGroup=65536//cfg['count'],seed=cfg['seed'],source=z['bank'],parts=parts)


if __name__=='__main__':
    pin=(INDEX/'verifier/REVISION').read_text().strip()
    assert pin=='9d3ac1701450cee06016a8e7cb9c863ca7537dc0' and __debug__
    keys=['parent4','parent6','roundsdraw2','refitdraw0','refitdraw2','stardraw0','stardraw2',
          'restraineddraw0','restrained2draw0','annulardraw0','regulardraw0','regulardraw2',
          'regular2draw0','finedraw0','togetherdraw0']
    result=dict(pin=pin,panels={k:investigate(k) for k in keys})
    with (BASE/'directTails.json').open('x') as f:
        f.write(json.dumps(result,allow_nan=False,indent=1)+'\n')
