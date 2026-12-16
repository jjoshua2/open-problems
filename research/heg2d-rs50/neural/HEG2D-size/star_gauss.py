# SPDX-License-Identifier: Apache-2.0
"""A single charge coefficient, learned on the triangular 13/30 cell."""
from star_new import *
from refine_model import response
def train(name):
    n,tri,r,_=fetch(name)
    q=shells(n,tri)[1]
    z,f,l,h,v=bank(name,8)
    b=vectors(n,tri,r)['s8_8'][1]
    d,H=response(cost(z,f,l,h,b),f,l+2*(h@b),h)
    g=-np.exp(-q*q/4)
    D=d[12:]
    T=H[12:,12:]
    return dict(q=q,d=D,h=T,amplitude=-.5*g@D/(g@T@g),free=-.5*np.linalg.solve(T,D))
def strengths(r):
    a=read('training')['t30']['amplitude']
    return dict(time=a*(r/30)**1.5,root=a*np.sqrt(r/30),constant=a,unit=tau50*(r/50)**1.5/r)
def design(n,tri,r):
    _,q,O,M=shells(n,tri)
    v=vectors(n,tri,r)
    out={key:v[key] for key in corners}
    changes={}
    for key,a in strengths(r).items():
        G=-a*np.exp(-q*q/4)
        changes[key]=G
        for k in (corners if key=='time' else ['s8_8']):
            m,b=v[k]
            u=b.copy()
            u[12:]=G
            out[key+'_'+k]=m,u
    return out,changes
def gaussian(name):
    n,tri,r,_=fetch(name)
    choices,_=design(n,tri,r)
    save(root/(name+'_guard.json'),stress(name,choices))
    Q={}
    for j in [4,8]:
        a=bank(name,j)[:4]
        for k,(m,b) in choices.items():
            if j==m:Q[k]=cost(*a,b)
    np.savez_compressed(root/(name+'_gauss.npz'),**Q)
def score_gauss(name):
    n,tri,r,_=fetch(name)
    p=read(name+'_guard')
    Q=dict(np.load(root/(name+'_gauss.npz')))
    for k in corners:np.testing.assert_allclose(Q[k],np.load(root/(name+'_arms.npz'))[k],rtol=0,atol=1e-9)
    ok=safety(name)['ok']
    _,changes=design(n,tri,r)
    def measure(keys,c):
        return compare([Q[k] for k in keys],{i:d for i,d in enumerate(c) if d},ok and all(p[k]<0 for k in keys))
    gains={k:measure(['s8_8',k+'_s8_8'],[1,-1]) for k in changes}
    updates={k:measure(['time_'+b for b in corners]+corners,np.r_[c,-c]) for k,c in zip(labels,mat)}
    pred=response_model(n,tri,r)@changes['time']
    print(name,'time,root,const,unit',[(np.round(a['value'],2).tolist(),a['admit']) for a in gains.values()],flush=True)
    print('shift',pred.round(2),[(np.round(a['value'],2).tolist(),a['admit']) for a in updates.values()],flush=True)
    return dict(strength=strengths(r),arms={k:describe(q) for k,q in Q.items()},gains=gains,shifts=updates,pred=pred)
if __name__=='__main__':
    if sys.argv[1]=='train':
        save(root/'training.json',{k:train(k) for k in ('s30','t30','s14','t14','s9')})
    else:
        for name in read(sys.argv[1]):
            gaussian(name)
            save(root/(name+'_gauss.json'),score_gauss(name))
