import numpy as np, pair
from rot import c3_perm
for L in (2,8):
    c=pair.dirac(L,L); f=c.f; N=c.N
    perm=c3_perm(L)
    invs=[np.argsort(p) for p in (np.arange(N), perm, perm[perm])]
    X=np.load(f'../prior/second/start{L}.npy') if L!=2 else np.load('start2.npy')
    def psi(x):
        up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
        sign, ld=np.linalg.slogdet(f[np.ix_(up,dn)])
        if int(up.sum())&1: sign=-sign
        return sign*np.exp(ld)
    rats=[]
    for x in X[:8]:
        a=[psi(x[inv]) for inv in invs]
        rats.append([a[1]/a[0] if a[0]!=0 else np.nan, a[2]/a[0] if a[0]!=0 else np.nan])
    print(L, np.round(rats,4))
