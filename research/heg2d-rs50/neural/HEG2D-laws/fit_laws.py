# SPDX-License-Identifier: Apache-2.0
"""Fit low-dimensional controls on the archived compact ensembles only."""
from laws import *
from scipy.optimize import minimize
from replay_triads import stats,pair,combine
def read(s,n):
    return np.load(out/f'metric{s}_{n}.npy',mmap_mode='r')
def optimize(rows,func,dim):
    def objective(x):
        a=func(x)
        y=[evaluate(z,a).reshape(-1,2) for z in rows]
        return np.mean([softmax(r[:,0])@r[:,1] for r in y])+.01*(x@x)
    opt=minimize(objective,np.zeros(dim),method='BFGS',tol=1.e-5,options={'eps':1.e-5})
    assert np.linalg.norm(opt.jac)<.005
    return func(opt.x),opt.x
def fit(n):
    rows=[read(s,n) for s in dev]
    t=.2*n
    P,Q,V,S,W,J,I,C,U,B,Z,T=np.eye(12)
    rules={'clock':(lambda x:t*(np.exp(x[0])*S+np.exp(-x[0])*Q),1),
           'two':(lambda x:t*((1+x[0])*S+(1+x[1])*Q),2),
           'jac':(lambda x:t*((1+x[0])*S+(1+x[1])*Q)+x[2]*J,3),
           'chain':(lambda x:t*((1+x[0])*S+(1+x[1])*Q+x[2]*(B-S))+x[3]*(I-t*Q)+x[4]*J,5),
           'pairfit':(lambda x:t*((1+x[0])*P+(1+x[1])*Q),2)}
    r={'steinTime':t*(1.5*S+Q/1.5),'steinPair':t*(1.5*S+Q),'thirds':t*(2*S/3+Q)}
    for key,(rule,m) in rules.items():
        a,x=optimize(rows,rule,m)
        print(n,key,x.round(4))
        r[key]=a
    for key,a in r.items():
        pairs=[pair(evaluate(z,a),evaluate(z,methods(n)['smooth'])) for z in rows]
        print(n,key,np.round(combine(pairs),4),round(min(stats(evaluate(z,a))[3] for z in rows),3))
    return r
def apply(s,rules):
    a={}
    for n,variants in rules.items():
        z=read(s,n)
        for k,b in variants.items():a[k+str(n)]=evaluate(z,b)
    np.savez_compressed(out/f'fit{s}.npz',**a)
if __name__=='__main__':
    rules={n:fit(n) for n in (5,8)}
    (out/'fit.json').write_text(json.dumps(rules,default=lambda a:a.tolist(),indent=2))
    for s in dev+test:
        while not (out/f'arms{s}.npz').exists(): time.sleep(2)
        time.sleep(1)
        apply(s,rules)
