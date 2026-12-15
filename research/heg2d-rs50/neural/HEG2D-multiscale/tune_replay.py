# SPDX-License-Identifier: Apache-2.0
"""At fixed coordinates the integrated estimator is quadratic in the amplitude scale."""
import numpy as np
from scipy.optimize import minimize_scalar
from pathlib import Path
import json
root=Path('response2')
def vary(d,t):
    a,b,c=d['soft'],d['gauss'],d['strong']
    np.testing.assert_allclose(a[:,:,0]+c[:,:,0],2*b[:,:,0],atol=1.e-11,rtol=0)
    r=(t-1)/.05
    return b+.5*r*((c-a)+r*(a+c-2*b))
def energy(d,t):
    a=vary(d,t)
    l,e=a[:,:,0],a[:,:,1]
    w=np.exp(l-l.max())
    return float((w*e).sum()/w.sum())
def estimate():
    rows=[dict(np.load(root/f'trainGauss{s}.npz')) for s in range(642817,642821)]
    def objective(t,ds):return np.mean([energy(r,t) for r in ds])
    def fit(ds):
        sol=minimize_scalar(objective,args=(ds,),method='bounded',bounds=(.75,1.35),options=dict(xatol=1e-9))
        assert sol.success
        return float(sol.x)
    t=fit(rows)
    cv=[fit(rows[:j]+rows[j+1:]) for j in range(4)]
    doc=dict(scale=t,leave_one_out=cv,held_gains=[energy(d,c)-energy(d,1.) for d,c in zip(rows,cv)])
    path=root/'tune.json'
    if path.exists():
        ref=json.loads(path.read_text())
        for k in ref:np.testing.assert_allclose(ref[k],doc[k],atol=1.e-5,rtol=0)
    else:path.write_text(json.dumps(doc,indent=2))
    print(doc)
if __name__=='__main__':estimate()
