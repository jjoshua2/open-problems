# SPDX-License-Identifier: Apache-2.0
"""Train linear variance controls on the previous study, then freeze before evaluation."""
import numpy as np
import json, time, sys
from design import root, series, old, new
from replay_triads import stats, pair, combine

def data(s,chosen):
    d = series(s,chosen)
    d['prior'] = np.load(f'order/next{s}.npz')['compact'] if s in old else np.load(root/f'prior{s}.npy')
    return d,np.load(root/f'score{s}.npy')

def fit(rows):
    # Center each run to regress its influence on scores. At evaluation,
    # subtract the uncentered sample mean of the fitted observable.
    X,Y = [],[]
    for d,x in rows:
        X.append(x-x.mean(0))
        Y.append(np.column_stack([stats(v)[1].ravel() for v in d.values()]))
    x,y = np.vstack(X),np.vstack(Y)
    a = x.T@x
    return np.linalg.solve(a+.01*np.diag(a.diagonal()),x.T@y)

def report(rows):
    res = []
    for i,(d,x) in enumerate(rows):
        beta = fit(rows[:i]+rows[i+1:])
        q = (x@beta).reshape(24,400,-1)
        v = {k:stats(r)[1] for k,r in d.items()}
        c = {k:z-q[:,:,j] for j,(k,z) in enumerate(v.items())}
        def err(z):
            y = z.mean(1)
            return np.array([y.mean(),y.std(ddof=1)/np.sqrt(24)])
        res.append([[err(z[k]-z.get(b,0)) for z in (v,c)] for k,b in
                    [('base',''),('historical_linear','base'),('prior','base'),
                     ('t4n4_linear','t4n4_quadratic'),('t4n4_trap','t4n4_linear')]])
    a = np.array(res)
    print('Leave-one-run-out chain errors before and after',a[:,:,:,1].mean(0),flush=True)

def run(s,chosen,beta,keys):
    d,x = data(s,chosen)
    assert list(d)==list(keys)
    q = (x@beta).reshape(24,400,-1)
    # Only the columns used in the replay are required.
    y = np.stack(list(d.values()),axis=2)
    assert np.isfinite(y).all() and np.isfinite(q).all()
    np.savez_compressed(root/f'series{s}.npz',names=keys, y=y, q=q)
    print('prepared',s,flush=True)

if __name__=='__main__':
    chosen = json.loads((root/'frozen.json').read_text())
    rows = [data(s,chosen) for s in old]
    report(rows)
    beta = fit(rows)
    keys = list(rows[0][0])
    np.savez(root/'regression.npz',beta=beta,names=keys)
    if 'development' in sys.argv: sys.exit()
    for s in new:
        while not all((root/f).exists() for f in [f'metric{s}.npz',f'prior{s}.npy',f'score{s}.npy']):
            time.sleep(2)
        time.sleep(1)
        run(s,chosen,beta,keys)
