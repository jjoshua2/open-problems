# SPDX-License-Identifier: Apache-2.0
"""Cross-check the repeat's crystal split diagnostics without changing historical cards."""
from pathlib import Path
import argparse
import json
import numpy as np
from splitsC import OUT, read, digest, check, pair, reduce, se, summarize, ratio_rows

LABELS=['E','T','V','B','Bragg']

def halves(y,n):
    if n not in (1024,4096) or y.shape!=(8,n,10) or not np.isfinite(y).all():
        raise ValueError('Expected a complete crystal run with eight chains')
    w,e,t,b,_,_,_,br,_,_=y.transpose(2,0,1)
    data=dict(zip(LABELS,(e,t,e-t,b,br)))
    m=np.stack([w]+[w*x for x in data.values()],axis=2).reshape(8,2,n//2,6).sum(2)
    return m,data,w

def audit(t,old,outdir=OUT,workdir=Path("work/dilation33")):
    key='directC1'+str(t)
    path=outdir/(key+'.json')
    d=read(path)
    bank=workdir/(key+'.npz')
    assert digest(bank)==d['bank']
    n=1024 if old else 4096
    assert d['count']==d['cfg']['count']==n and d['chains']==8
    with np.load(bank,allow_pickle=False) as f:
        assert json.loads(f['meta'].item())==d['cfg']
        m,data,w=halves(f['rows'],n)
    blocks=summarize({k:ratio_rows(x,w) for k,x in data.items()})
    v,a=reduce(m[::2].sum(1))
    u,b=reduce(m[1::2].sum(1))
    delta=np.vstack([a-u,v-b])
    obj=dict(labels=LABELS,sums=m,whole=pair(m),uniform=pair(m[::2]),ordered=pair(m[1::2]),
             start=v-u,startSE=np.hypot(se(a),se(b)),deleteStart=[delta.min(0),delta.max(0)],
             source=digest(path))
    for j,k in enumerate(LABELS):
        card=d['stats'][k]
        check(blocks['stats'][k]['blocks']['512'],card['blocks']['512'])
        check([obj['start'][j],obj['startSE'][j]],card['start'])
        check([obj['whole']['time'][j],obj['whole']['timeSE'][j]],card['time'])
    out=outdir/(key+'split.json')
    if old:
        ref=read(out)
        assert ref.pop('script')==digest(Path('dilation33/splitsC.py'))
        assert ref==json.loads(json.dumps(obj,default=lambda x:x.tolist()))
    else:
        obj.update(script=digest(Path(__file__)),helpers=digest(Path('dilation33/splitsC.py')))
        with out.open('x') as f:
            json.dump(obj,f,allow_nan=False,default=lambda x:x.tolist(),separators=(',',':'))
            f.write('\n')
    print(key,n,'verified',d['flags'])

def fixture():
    y=np.zeros((8,4096,10))
    y[:,:,0]=1
    y[:,::4,0]=-1
    y[:,:2048,1]=7
    y[:,2048:,1]=2
    y[:,::4,1]+=3
    y[:,:,2]=1
    y[::2,:,7]=.125
    m,_,_=halves(y,4096)
    np.testing.assert_array_equal(m[...,0],1024)
    for h in (m,m[::2],m[1::2]):
        p=pair(h)
        np.testing.assert_array_equal(p['halves'][:,:3],[[5.5,1,4.5],[.5,1,-.5]])
        np.testing.assert_array_equal(p['delete'],[[5,0,5,0,0]]*2)
    for bad in (y[:,:-1],y[:,:1024],y[:-1]):
        try:
            halves(bad,4096)
        except ValueError:
            continue
        raise AssertionError('Accepted truncated input')
    # Exercise the full repeat writer against a perturbed deterministic fixture.
    # Only synthetic rows are written under this private temporary directory.
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(prefix='heg-split-fixture-') as tmp:
        root=Path(tmp)
        rows=y+0.01*np.sin(np.arange(y.size).reshape(y.shape)*.13)
        cfg=dict(count=4096,fixture=True)
        bank=root/'directC10.npz'
        np.savez(bank,rows=rows,meta=json.dumps(cfg))
        w,e,t,b,_,_,_,br,_,_=rows.transpose(2,0,1)
        stats=summarize({k:ratio_rows(x,w) for k,x in zip(LABELS,(e,t,e-t,b,br))})
        card=dict(cfg=cfg,count=4096,chains=8,bank=digest(bank),stats=stats['stats'],flags=['synthetic'])
        (root/'directC10.json').write_text(json.dumps(card,default=lambda x:x.tolist(),allow_nan=False))
        audit(0,False,root,root)
        obj=read(root/'directC10split.json')
        np.testing.assert_allclose(np.array(obj['sums']).sum(1)[:,0],w.sum(1))
        assert obj['source']==digest(root/'directC10.json')
        assert abs(obj['whole']['time'][0]-5)<.001
    print('Signed fixture, long writer and three truncations passed')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=('fixture','historical','repeat'))
    mode=ap.parse_args().mode
    fixture()
    if mode!='fixture':
        for t in range(2):
            audit(t,mode=='historical')
