"""All selection uses only ladder labels and the associated projected Hamiltonians."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import json
from pathlib import Path
import numpy as np
from quick import read
from paths import base,extra,subset
from cases import train,targets
import pandas as pd
def load_blocks(df):
    result=[]
    for row in df.itertuples():
        with np.load(Path('work')/row.part/f'{row.graph}_{row.U}.npz') as f:
            result.append((list(f['keys']),f['G'],f['A'],f['HH']))
    return result
def subenergy(bl,names):
    return np.array([subset(names,*b)[0] for b in bl])
def features(s):
    return np.column_stack([np.ones(len(s)),np.log(s.K2_var/s.N),
          (s.free_gap<1e-8).astype(float),np.log(np.maximum(.10,s.free_gap)),
          np.log(s.U/8),2.*s.per_spin/s.N,np.log(s.N/10)])
def fit(s):
    assert len(s)==len(train)*len(targets) and (s.part=='train').all()
    X=features(s)
    y=np.log((s.K2-s.exact)/s.N)
    # Fixed model comparisons. Predict errors, not upper or lower bounds.
    coeff={}
    for name,count in [('constant',1),('variance',2),('open_flag',3),('gap',4),('full',7)]:
        coeff[name]=np.linalg.lstsq(X[:,:count],y,rcond=None)[0].tolist()
    blocks=load_blocks(s)
    small=[]
    path=[]
    # Forward selection by mean fraction of the split2 error recovered.
    for k in range(4):
        options={}
        for op in extra:
            if op in small:continue
            e=subenergy(blocks,base+small+[op])
            options[op]=np.mean((s.split2-e)/(s.split2-s.exact))
        op=max(options,key=lambda t: round(options[t],9))
        small.append(op)
        path.append(dict(op=op,mean_removed=options[op]))
    return dict(coeff=coeff,path=path)
def apply(s,fit):
    X=features(s)
    blocks=load_blocks(s)
    out=s[['part','graph','U','N','per_spin','free_gap','exact','parent','K2','K2_var','K3','K4','K6','split2','path2','end2']].copy()
    out['err']=(s.K2-s.exact)/s.N
    for name,c in fit['coeff'].items():
        out['pred_'+name]=np.exp(X[:,:len(c)]@np.array(c))
    for k in (1,2,3,4):
        out['reduced'+str(k)]=subenergy(blocks,base+[item['op'] for item in fit['path'][:k]])
    return out
def describe(out):
    print('Forecast of absolute error per site after two steps')
    for x in [k for k in out if k.startswith('pred_')]:
        z=np.abs(np.log(out[x]/out.err))
        print(x, 'median factor, within 2x, MAE x 1000, log RMSE',np.exp(np.median(z)),sum(z<=np.log(2)),1000*(out[x]-out.err).abs().mean(),np.sqrt((z*z).mean()))
    for f in [out,out[out.free_gap<1e-8],out[out.free_gap>1e-8]]:
        print(len(f),'K2 gap*1000',np.median(f.err*1000),'K2 gap/var median',np.median(f.err*f.N/f.K2_var))
        for x in ['reduced1','reduced2','reduced3','reduced4','path2','end2']:
            print(x, np.round([np.median((f.split2-f[x])/(f.split2-f.exact)),np.mean((f.split2-f[x])/(f.split2-f.exact))],4))
if __name__=='__main__':
    df=read('train').query("host=='SlaterG'").copy()
    fitres=fit(df)
    print(json.dumps(fitres,indent=2))
    Path('fit.json').write_text(json.dumps(fitres,indent=2)+'\n')
    describe(apply(df,fitres))
