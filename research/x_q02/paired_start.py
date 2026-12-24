import numpy as np, glob, json
def load(t):
    fs=sorted(glob.glob(f'blocks_{t}/block_*.npz'))
    return np.concatenate([np.load(f)['eloc'] for f in fs],1)
out={}
S=load('star'); P=load('pr52')
for nm,idx in (('all',slice(None)),('uniform',slice(0,None,2)),('compressed',slice(1,None,2))):
    a=S[idx].mean(1); b=P[idx].mean(1)
    g=b.mean()-a.mean(); se=np.hypot(a.std(ddof=1)/np.sqrt(len(a)), b.std(ddof=1)/np.sqrt(len(b)))
    out[nm]=dict(star=[a.mean(),a.std(ddof=1)/np.sqrt(len(a))],pr52=[b.mean(),b.std(ddof=1)/np.sqrt(len(b))],gain_pr52_minus_star=[g,se])
print(json.dumps(out,indent=1))
json.dump(out,open('paired_start.json','w'),indent=1)
