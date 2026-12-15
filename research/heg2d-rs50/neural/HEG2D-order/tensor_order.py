# SPDX-License-Identifier: Apache-2.0
"""Three-body angular harmonics of the neighborhood in final physical coordinates."""
from peaks_order import *
from ctypes import CDLL,c_int,c_void_p
from modes import DEN
from scipy.optimize import minimize
B=np.array([20.,35.,60.,100.])
fn=CDLL(str((root/'bond.so').resolve())).bonds
fn.argtypes=[c_int]+[c_void_p]*4
fn.restype=None
def features(x):
    x=np.ascontiguousarray(x,dtype=float)
    assert x.shape==(len(x),26,2)
    F=np.zeros((len(x),32));G=np.zeros((len(x),32,52))
    fn(len(x),*(a.ctypes.data for a in (B,x,F,G)))
    return F,G
def part(t):
    s,i=t
    with np.load(root/f'phys{s}.npz') as z:
        x,u,v=[z[k][i:i+1200] for k in ['x','u','v']]
    F,G=features(x)
    return F,2.e6/DEN*(G@(u-v)[:,:,None])[:,:,0],1.e6/DEN*(G@G.transpose(0,2,1))
def run():
    with ProcessPoolExecutor(6) as pool:
        jobs=pool.map(part,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            F,H,Q=map(np.concatenate,zip(*(next(jobs) for _ in range(8))))
            z=np.load(root/f'phys{s}.npz')
            np.savez(root/f'tensor{s}.npz',F=F,H=H,Q=Q,e=z['e'],l=z['log'])
            print(s,flush=True)
def data(s):
    with np.load(root/f'tensor{s}.npz') as z:return tuple(z[k] for k in 'lFeHQ')
def eval_at(a,z):
    l,F,e,H,Q=z
    return np.c_[l+2*F@a,e+(H+Q@a)@a].reshape(24,400,2)
def objective(a,z):
    l,F,e,H,Q=z
    q=Q@a
    y=e+(H+q)@a
    w=softmax(l+2*F@a)
    m=w@y
    return m,w@(H+2*q)+2*(w*(y-m))@F
def fit(zs,idx,reg):
    A=np.mean([z[4].mean(0) for z in zs],0)
    S=np.sqrt(A.diagonal())
    def fn(b):
        a=np.zeros(len(S))
        a[idx]=b/S[idx]
        E,g=zip(*(objective(a,z) for z in zs))
        return np.mean(E)+reg*b@b,np.mean(g,0)[idx]/S[idx]+2*reg*b
    res=minimize(fn,np.zeros(len(idx)),jac=True,method='BFGS',tol=1e-6)
    assert np.linalg.norm(res.jac)<1e-3
    a=np.zeros(len(S))
    a[idx]=res.x/S[idx]
    return a
def optimize():
    from replay_triads import pair,stats,combine
    # Fit on the two old split / motion mixture samples. Reuse four direct split runs for exploration only.
    zs=list(map(data,seeds[:2]))
    opt={}
    for name,hs in dict(pair=[0],vector=[0,2],quad=[0,2,3],hex=[0,2,7],tensor=[0,1,2,3,4,5,6,7],higher=[0,3,4,5,6,7]).items():
        for reg in [.1,.01]:
            idx=np.concatenate([np.arange(4*h,4*h+4) for h in hs])
            a=fit(zs,idx,reg)
            opt[name+str(reg)]=a
    res={k:[] for k in opt}
    for s in seeds:
        z=data(s)
        for k,a in opt.items():res[k].append(pair(eval_at(a,z),eval_at(a*0,z)))
    for k,r in res.items():print(k,np.round(np.array(r)[:,0],3),np.round(combine(r[2:]),3))
    np.savez(root/'params.npz',**opt)
if __name__=='__main__':run();optimize()
