# SPDX-License-Identifier: Apache-2.0
"""Use measured static structure factors to tie amplitude and backflow."""
from fit_power import *
from choose_power import fit
def structure(s):
    z=np.load(root/f'base{s}.npz')
    x=z['x']
    wt=np.exp(z['log']-z['log'].max())
    k=K[abc[0]]
    def values(x):
        rho=np.exp(1j*(k@x.transpose(0,2,1))).sum(-1)/np.sqrt(26)
        return np.add.reduceat(abs(rho)**2,starts,axis=1)/sizes
    return wt@np.vstack([values(t) for t in np.array_split(x,100)])/wt.sum()
if __name__=='__main__':
    S=np.mean([structure(s) for s in trainids],0)
    m,f,h,c=fit(trainids)
    a,p=np.split(m['both'],2)
    print(np.round(np.c_[scale/(2*np.pi)**2,S,a,p,-p/S],4))
    R=h+.15*np.diag(h.diagonal())+20*c
    A,B=np.split(np.eye(34),2,axis=1)
    def fit_tied(q):
        V=B-A*q
        return -V@np.linalg.solve(V.T@R@V,V.T@f)
    models=dict(gauss=fit_tied(1/S),div=fit_tied(np.ones_like(S)),replace=np.r_[-p/S,p],excess=fit_tied(1/S-1),corrected=np.r_[p*(1-1/S),p])
    for k,v in models.items():
        print(k,v@(f+.5*h@v),abs(v[17:]).sum(),np.sqrt(v@c@v))
    np.savez(root/'structure.npz',S=S,**models)
