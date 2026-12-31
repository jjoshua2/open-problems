# SPDX-License-Identifier: Apache-2.0
"""Post-measurement split diagnostics for both short crystal paths. Retain every row."""
import argparse
from pathlib import Path
import json
import numpy as np
from ledger33 import OUT,read,digest,check
from stats31 import ratio_rows,summarize

def reduce(m):
    assert m.shape[0]>=3
    def avg(y):
        v=y.sum(axis=0)
        assert (v[...,0]>0).all()
        return v[...,1:]/v[...,0,None]
    return avg(m),np.stack([avg(np.delete(m,i,0)) for i in range(len(m))])

def se(loo):
    return loo.std(0)*np.sqrt(len(loo)-1)

def pair(m):
    v,x=reduce(m)
    z=v[0]-v[1]
    w=x[:,0]-x[:,1]
    return dict(halves=v,time=z,timeSE=se(w),delete=[w.min(0),w.max(0)])

def run(t,save):
    key=f'directC1{t}'
    file=OUT/(key+'.json')
    d=read(file)
    name=OUT/(key+'split.json')
    labels=['E','T','V','B','Bragg']
    if save:
        path=Path('work/dilation33',key+'.npz')
        assert digest(path)==d['bank']
        with np.load(path,allow_pickle=False) as f:
            y=f['rows']
            assert json.loads(f['meta'].item())==d['cfg']
        assert y.shape==(8,1024,10)
        w,e,T,B,old,U,P,br,pin,q=y.transpose(2,0,1)
        data=dict(zip(labels,(e,T,e-T,B,br)))
        u=np.stack([w]+[w*r for r in data.values()],axis=2)
        m=u.reshape(8,2,512,6).sum(2)
        block=summarize({k:ratio_rows(x,w) for k,x in data.items()})
        for k in labels:
            check(block['stats'][k]['blocks']['512'],d['stats'][k]['blocks']['512'])
    else:
        m=np.array(read(name)['sums'])
    whole=pair(m)
    sub=[pair(m[i::2]) for i in range(2)]
    v,a=reduce(m[::2].sum(1))
    w,b=reduce(m[1::2].sum(1))
    start=v-w
    startSE=np.hypot(se(a),se(b))
    diff=np.vstack([a-w,v-b])
    data=dict(labels=labels,sums=m,whole=whole,uniform=sub[0],ordered=sub[1],
              start=start,startSE=startSE,deleteStart=[diff.min(0),diff.max(0)],
              source=digest(file),script=digest(Path(__file__)))
    for j,k in enumerate(labels):
        check([start[j],startSE[j]],d['stats'][k]['start'])
        check([whole['time'][j],whole['timeSE'][j]],d['stats'][k]['time'])
        if abs(start[j])>3*startSE[j] or abs(whole['time'][j])>3*whole['timeSE'][j]:
            print(key,k,start[j],diff[:,j].min(),diff[:,j].max(),
                  [x['time'][j] for x in sub],np.array(whole['delete'])[:,j])
    obj=json.loads(json.dumps(data,allow_nan=False,default=lambda x:x.tolist()))
    if save:
        with name.open('x') as f:
            json.dump(obj,f,separators=(',',':'),allow_nan=False)
            f.write('\n')
    else:
        assert read(name)==obj

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    for i in (0,1):
        run(i,ap.parse_args().save)
