import json,numpy as np
from pathlib import Path
base=Path('modes/data')
def read(f):return json.load(open(base/(f+'.json')))
def estimate(kind):
    t=np.array([30.,60.,100.])
    z=[read(kind+str(int(k))+'_128') for k in t]
    e,s=np.array([a['se'] for a in z]).T
    def fit(x):
        H=np.stack([np.ones_like(x),x],1)/s[:,None]
        cov=np.linalg.inv(H.T@H)
        b=cov@H.T@(e/s)
        return [b[0],np.sqrt(cov[0,0]),np.sum((e/s-H@b)**2)]
    half=[]
    for a in z:
        r=np.diff(np.array(a['half']),axis=0)[0]
        half.append([r.mean(),r.std(ddof=1)/np.sqrt(len(r))])
    return dict(linear=fit(t),quadratic_only=fit(t*t),half2_minus_1=half,means=e.tolist(),errors=s.tolist())
p=estimate('paired');s=estimate('slater')
m=read('paired60_256')['se']
a=dict(paired=p,slater=s,slater_minus_paired=[s['linear'][0]-p['linear'][0],np.hypot(s['linear'][1],p['linear'][1])],population_shift=[m[0]-p['means'][1],np.hypot(m[1],p['errors'][1])])
print(a)
(base/'projector.json').write_text(json.dumps(a,indent=1)+'\n')
