# SPDX-License-Identifier: Apache-2.0
"""Replay all frozen amplitude fits from sufficient statistics without the compiled kernels."""
from replay_evolve import *
from scipy.optimize import minimize
from scipy.special import softmax,logsumexp
trainids=list(range(642817,642821))
def fit(rows):
    def objective(a):
        loss=.001*(a@a)
        grad=.002*a
        for l,F,e,h,Q in rows:
            q=Q@a
            p=softmax(l+F@a)
            y=e+(h+q)@a
            m=p@y
            grad+=(p@(h+2*q)+(p*(y-m))@F)/len(rows)
            loss+=m/len(rows)
        return loss,grad
    res=minimize(objective,np.zeros(rows[0][1].shape[1]),jac=True,method='BFGS',tol=1.e-6)
    assert np.linalg.norm(res.jac)<.002
    return res.x
def verify():
    from replay_triads import pair
    alpha=json.loads((previous/'tune.json').read_text())['scale']
    ref=[vary(np.load(previous/f'trainGauss{s}.npz'),alpha) for s in trainids]
    offset=[]
    for name in ['path','deep','split','soft','d2','d3','d6','d12','force','static']:
        info=json.loads((out/f'{name}.json').read_text())
        rows=[]
        for s in trainids:
            dat=np.load(out/f'fit_{name}_{s}.npz')
            rows.append(tuple(dat[k] for k in 'lFehQ'))
        a=fit(rows)
        np.testing.assert_allclose(a,info[name] if name in ['force','static'] else info['a'],rtol=0,atol=5e-5)
        if name in ['path','deep']:
            shifts=[logsumexp(row[0]+row[1]@info['a'])-logsumexp(y[:,:,0]) for row,y in zip(rows,ref)]
            offset.extend([*info['a'],np.mean(shifts)])
        if name=='force':
            leading=fit([(l,F[:,::2],e,h[:,::2],Q[:,::2,::2]) for l,F,e,h,Q in rows])
            np.testing.assert_allclose(leading,info['leading'],rtol=0,atol=5.e-5)
        if 'cv' in info:
            for i,((l,F,e,h,Q),y) in enumerate(zip(rows,ref)):
                cv=fit(rows[:i]+rows[i+1:])
                b=np.array(info['cv'][i])
                np.testing.assert_allclose(cv,b,atol=5e-5,rtol=0)
                z=np.c_[l+F@b,e+(h+Q@b)@b].reshape(y.shape)
                np.testing.assert_allclose([*pair(z,y),stats(z)[3]],info['test'][i],rtol=0,atol=1.e-8)
        print(name,np.round(a,6))
    np.testing.assert_allclose(offset,json.loads((out/'offset.json').read_text()),atol=1.e-9,rtol=0)
if __name__=='__main__':verify()
