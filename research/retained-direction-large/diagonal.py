"""Transfer the retained direction to a new space of local diagonal Hubbard correlations."""
import numpy as np,json
from pathlib import Path
from project import fit,measure
def load(u,seed):
    z=np.load(f'hu/diag{u}-{seed}.npz')
    return np.column_stack([np.ones(len(z['el'])),z['f']]),np.column_stack([z['el'],z['h']]),json.loads(str(z['info']))
def run(u):
    a,b,meta=zip(*(load(u,s) for s in (15901,15902)))
    x,y=np.concatenate(a),np.concatenate(b)
    arms={}
    for k in ('history','reset'):
        arms[k]=fit(x,y,64,k=='history')
    one=np.diag([1,1]+[0]*9)
    arms['freeH']=fit(x@one,y@one,64,False)
    # Scale after normalizing in the same training metric as the spin trial.
    for key in list(arms):
        arms[key+'_half']=[]
        for row in arms[key]:
            c=.5*np.array(row['coef'])
            c[0]+=.5
            arms[key+'_half'].append(dict(coef=c.tolist()))
    results=dict(train=meta,fits=arms,tests=[])
    for s in [15911,15912]:
        if not Path(f'hu/diag{u}-{s}.npz').exists():continue
        x,y,t=load(u,s)
        r=measure(x,y,64,t['chains'],arms)
        results['tests'].append(dict(info=t,result=r))
        for key in ['history','history_half','reset_half','freeH_half','freeH']:
            print(u,s,key,'paired',np.round(np.array(r[key][-1]['paired'])*1.e6,2),'direct',np.round(np.array(r[key][-1]['raw'])*1.e6,2))
    Path(f'diag-{u}.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    run(8)
    run(4)
