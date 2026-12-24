# Crowded-start / trap test: cluster inits sampled briefly; logabs should not exceed ordinary.
import subprocess, os, json, sys
import numpy as np
from common import *
env=dict(os.environ,OMP_NUM_THREADS='3')
res={}
for params,tag in [('params-final.txt','final'),('params-orig.txt','orig')]:
    for mode in ['cluster','cluster2']:
        out=f'crowd-{tag}-{mode}.bin'
        subprocess.run(['./kernel','sample',params,'777','32','0','16','50','0.55',mode,out],
                       check=True,env=env,stderr=open(f'crowd-{tag}-{mode}.log','w'))
        X,la,acc=read_X(out); la=la.reshape(X.shape[0],X.shape[1])
        res[f'{tag}_{mode}']=dict(logabs_first_mean=float(la[:,0].mean()),logabs_first_max=float(la[:,0].max()),
            logabs_last_mean=float(la[:,-1].mean()),logabs_last_max=float(la[:,-1].max()),
            logabs_all_max=float(la.max()),acc=float(acc.mean()))
        print(tag,mode,res[f'{tag}_{mode}'],flush=True)
json.dump(res,open('crowd.json','w'),indent=1)
