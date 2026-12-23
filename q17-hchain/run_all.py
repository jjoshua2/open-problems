import json, numpy as np
from hchain import sample, logpsi_eloc
listed={(10,10):-0.499980,(10,15):-0.499989,(8,10):-0.499985,(8,15):-0.499993,
        (6,10):-0.499991,(6,15):-0.499990,(4,10):-0.4999977,(4,15):-0.4999991}
res=[]
for (N,R),bar in listed.items():
    r=sample(N,float(R),W=1024,burn=1000,prod=8000,thin=4,seed=100+N*10+R,store=(N==4 and R==10))
    cfg=r.pop('configs',None)
    if cfg is not None: np.save('configs_4_10.npy',cfg)
    r['listed']=bar; r['margin']=bar-r['mean']
    print(r,flush=True); res.append(r)
json.dump(res,open('results.json','w'),indent=1)
