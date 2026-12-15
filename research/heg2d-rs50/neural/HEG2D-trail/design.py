# SPDX-License-Identifier: Apache-2.0
"""Use only historical samples for model development."""
from trail import root, rate, old, new, eval_at, np, json, sys
from scipy.optimize import minimize
from scipy.special import softmax
from replay_triads import stats,pair,combine

def arms(key):
    t,n = (rate,2) if key=='historical' else (int(key[1])*.1,int(key[3:]))
    h = t/n
    return dict(linear=[t,t,0,0,0,0], quadratic=[t,t*t,0,0,0,0],
                left=[0,0,1,1,0,0], divided=[0,0,1,h,0,0],
                trap=[-h/2,-h/2,1,1,h/2,h/2], end=[0,0,0,0,t,t],
                leftquad=[0,0,1,t,0,0])

def optimize(rows,start,mat,ridge):
    def loss(b):
        a = start+mat@b
        val = ridge*(b@b)
        grad = 2*ridge*b
        for z in rows:
            q = z[:,14:].reshape(-1,6,6)
            w = softmax(z[:,0]+z[:,2:8]@a)
            e = z[:,1]+z[:,8:14]@a+z[:,14:]@np.outer(a,a).ravel()
            val += (w@e)/len(rows)
            grad += mat.T@(w@(z[:,8:14]+2*q@a)+(w*(e-w@e))@z[:,2:8])/len(rows)
        return val,grad
    o = minimize(loss, np.zeros(mat.shape[1]),jac=True,method='BFGS',tol=1.e-6)
    assert np.linalg.norm(o.jac)<1.e-4
    return start+mat@o.x

def fitted(rows,key):
    t = int(key[1])*.1
    start = np.array(arms(key)['linear'])
    # Unit changes are fractions of total strength on the frozen and endpoint difference terms.
    shape = np.array([[1,0,-1,0],[0,1,0,-1],[0,0,0,0],[0,0,0,0],[0,0,1,0],[0,0,0,1]])*t
    return {name:optimize(rows,start,shape[:,:k],ridge) for name,k,ridge in
            [('two',2,.02),('four',4,.02),('light',4,.001)]}

def series(s,chosen):
    z = np.load(root/f'metric{s}.npz')
    d = {'base':z['base'].reshape(24,400,2)}
    for key in z.files[1:]:
        row = z[key]
        methods = arms(key)
        if key in chosen: methods.update(chosen[key])
        for k,a in methods.items():
            d[key+'_'+k] = eval_at(row,a)
    return d

if __name__=='__main__':
    ids = [s for s in old if (root/f'metric{s}.npz').exists()]
    data = [np.load(root/f'metric{s}.npz') for s in ids]
    print(ids)
    chosen = {k:fitted([z[k] for z in data],k) for k in ['t2n2','t4n4','t6n6']}
    if 'freeze' in sys.argv:
        assert ids==old
        (root/'frozen.json').write_text(json.dumps(chosen,default=lambda a:a.tolist(),indent=2))
    d = [series(s,chosen) for s in ids]
    for k in data[0].files[1:]:
        print(k)
        for name in list(arms(k))+list(chosen.get(k,{})):
            a = k+'_'+name
            def delta(b):
                raw = [pair(y[a],y[b]) for y in d]
                return np.round(combine(raw) if len(ids)>1 else raw[0],3)
            print(name,delta('base'),delta(k+'_linear'),round(min(stats(y[a])[3] for y in d),3),
                  np.round(chosen.get(k,{}).get(name,[]),3))
