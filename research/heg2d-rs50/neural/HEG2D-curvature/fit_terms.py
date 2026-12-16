# SPDX-License-Identifier: Apache-2.0
"""Paired fits on frozen geometries. Coefficients of the full wavefunction stay frozen except the added amplitude."""
from analyze import *
from scipy.optimize import minimize

def objective(row,a):
    l,e=evaluate(row,a).transpose(2,0,1)
    w=weigh(l)
    mu=(w*e).sum()
    F,M,K=row[2:]
    g=(w[:,:,None]*(2*(e-mu)[:,:,None]*F+M+2*K@a)).sum((0,1))
    return mu,g

def fit(rows,initial,axes,penalty=.01):
    U=np.array(axes).T
    K=np.mean([r[-1].mean((0,1)) for r in rows],axis=0)
    H=U.T@K@U
    D=H.diagonal()**-.5
    e,V=np.linalg.eigh(D[:,None]*H*D)
    B=U@(D[:,None]*V[:,e>1.e-7]/np.sqrt(e[e>1.e-7]))
    # Unit step has unit mean kinetic cost. Regularize displacement from the start.
    def cost(y):
        mu,g=zip(*(objective(r,initial+B@y) for r in rows))
        return np.mean(mu)+penalty*(y@y),B.T@np.mean(g,axis=0)+2*penalty*y
    baseline=cost(np.zeros(B.shape[1]))[0]
    def fun(y):
        a,b=cost(y)
        return a-baseline,b
    sol=minimize(fun,np.zeros(B.shape[1]),jac=True,method='L-BFGS-B',
        options={'ftol':1.e-11,'gtol':1.e-6,'maxiter':200},bounds=[(-10.,10.)]*B.shape[1])
    assert np.linalg.norm(sol.jac)<.003 and max(abs(sol.x))<9.999,sol.message
    return initial+B@sol.x

def models(rows,spin,penalty=.01):
    def fit0(init,axes):
        return fit(rows,init,axes,penalty)
    pair_basis=[P,A,*R]
    full=[*pair_basis,T]
    arms=dict(pair=fit0(P+A,pair_basis),both=fit0(ref,full),curved=fit0(ref,full+[C]),
              tied=fit0(ref,[P,Q]),split=fit0(ref,[P,A,T]))
    if spin:
        arms.update(spin=fit0(ref,full+[As,S-A,X-As]),spinonly=fit0(ref,[As,S-A,X-As]),
                    mixed=fit0(ref,[X]),spinpair=fit0(ref,pair_basis+[As,T]),
                    spindiag=fit0(P+A,pair_basis+[As]))
    return arms
folds=[(['648113','648114'],['648221','648222'],True),
       (['42_P_21_21_50'],['fresh42_P_21_21_50'],True),
       (['37_P_37_0_40'],['fresh37_P_37_0_40'],False),
       (['37_P_37_0_75'],['fresh37_P_37_0_75'],False)]
if __name__=='__main__':
    data=load()
    for keys,tests,spin in folds:
        a=models([data[k] for k in keys],spin)
        print(keys,'coeffs', {k:np.round(v[0:7],3).tolist() for k,v in a.items() if k in ['both','spinonly','mixed','split','curved']})
        for k in tests:
            print(k)
            row=data[k]
            st={l:stats(row,v) for l,v in a.items()}
            print(*['%s %+.2f±%.2f/%.2f'%(l,*contrast(v,stats(row,ref))[:3]) for l,v in st.items()])
            print(*['%s-%s %+.2f±%.2f'%(i,j,*contrast(st[i],st[j])[:2]) for i,j in [('pair','both'),('curved','both'),('spin','both'),('spindiag','spin')] if i in st])
