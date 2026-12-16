# SPDX-License-Identifier: Apache-2.0
"""Report paired energy changes in microhartree per electron."""
from fit import *
from scipy.stats import rankdata
from scipy.special import ndtri
import sys
def rhat(a):
    def calc(x):
        t=ndtri((rankdata(x).reshape(2*len(x),-1)-.375)/(x.size+.25))
        n=t.shape[1]
        return float(np.sqrt((n-1)/n+t.mean(1).var(ddof=1)/t.var(1,ddof=1).mean()))
    return max(calc(a),calc(abs(a-np.median(a))))
def sem(x):return float(x.std(ddof=1)/np.sqrt(len(x)))
def measure(y,b):
    w=weights(y[:,:,0])
    e=y[:,:,1]
    mu=(w*e).sum()
    b=b[:,:,1]
    z=w*w.size*(e-mu)-(b-b.mean())
    loo=(mu-(w*e).sum(1))/(1-w.sum(1))-(b.sum()-b.sum(1))/(b.size-b.shape[1])
    se=max((len(b)-1)*sem(loo),*(sem(z.reshape(-1,j).mean(1)) for j in [10,20,40,80,160,b.shape[1]]))
    halves=[float((w[:,sl]*e[:,sl]).sum()/w[:,sl].sum()-b[:,sl].mean()) for sl in [slice(0,b.shape[1]//2),slice(b.shape[1]//2,None)]]
    return dict(delta=float(mu-b.mean()),se=se,overlap=float(1/(w.size*(w*w).sum())),max_weight=float(w.max()),
                rhat=rhat(z),halves=halves,omit=[float(loo.min()),float(loo.max())])
def run():
    mats={tuple(k.split('/')):v for k,v in np.load(root/'moments.npz').items()}
    saved=json.loads((root/'models.json').read_text())
    for name,d in emit(mats).items():
        for k,(feat,a) in d.items():
            assert saved[name][k][0]==feat
            np.testing.assert_allclose(saved[name][k][1],a,rtol=1.e-8,atol=1.e-8)
    results={}
    for s in order:
        d=dict(np.load(root/f'series_{s}.npz'))
        b=d.pop('base')
        row=dict(base=float(b[:,:,1].mean()),base_rhat=rhat(b[:,:,1]),seed=int(d.pop('seed')),checkpoint=str(d.pop('sha')),rates=d.pop('rates').mean(0).tolist())
        for k,y in d.items():
            assert np.isfinite(y).all()
            row[k]=measure(y,b[:,::b.shape[1]//y.shape[1]])
        results[s]=row
    print('field',*order)
    for k in d:
        print(k,*['%+.2f(%.2f)/%.2f'%(r[k]['delta'],r[k]['se'],r[k]['overlap']) for r in results.values()])
    return results
if __name__=='__main__':
    z=run()
    path=root/'results.json'
    if '--write' in sys.argv:path.write_text(json.dumps(z,indent=2,allow_nan=False))
    else:
        saved=json.loads(path.read_text())
        for s,d in z.items():
            assert set(saved[s])==set(d)
            for k,v in d.items():
                if isinstance(v,dict):
                    for key,val in v.items():np.testing.assert_allclose(val,saved[s][k][key],rtol=0,atol=1.e-8)
                elif isinstance(v,str):assert v==saved[s][k]
                else:np.testing.assert_allclose(v,saved[s][k],rtol=0,atol=1.e-8)
