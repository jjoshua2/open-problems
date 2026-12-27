import itertools, numpy as np, pair
from rot import c3_perm
L=2; N=12
c=pair.dirac(L,L); f=c.f
perm=c3_perm(L)
invs=[np.argsort(p) for p in (np.arange(N), perm, perm[perm])]

def logpsi_sign(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    sign, ld = np.linalg.slogdet(f[np.ix_(up, dn)])
    if (int(up.sum()) & 1): sign = -sign
    return ld, sign

def psi(x):
    ld, sg = logpsi_sign(x)
    return sg*np.exp(ld)

def summed_amp(x):
    return sum(psi(x[inv]) for inv in invs)

def rot_config(x, p):
    y=np.empty_like(x); y[p]=x; return y

cfgs=[]
for ups in itertools.combinations(range(N), 6):
    x=-np.ones(N,int); x[list(ups)]=1; cfgs.append(x)
X=np.array(cfgs)
idx={tuple(x):k for k,x in enumerate(X)}
bonds=list(zip(c.bi.tolist(), c.bj.tolist()))

def energy(amp):
    H=np.zeros_like(amp)
    for k,x in enumerate(X):
        for i,j in bonds:
            if x[i]==x[j]:
                H[k]+=0.25*amp[k]
            else:
                y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
                H[k]+=0.5*amp[idx[tuple(y)]]-0.25*amp[k]
    return np.dot(amp,H)/np.dot(amp,amp)/N

A=np.array([summed_amp(x) for x in X])
B=np.array([psi(x)+psi(rot_config(x,perm))+psi(rot_config(x,perm[perm])) for x in X])
print('E summed via inverse', energy(A))
print('E summed via rot_config', energy(B))
# local energy formula check
bad=0; mx=0
for k,x in enumerate(X):
    p=A[k]
    if abs(p)<1e-10: continue
    E=0
    for i,j in bonds:
        if x[i]==x[j]:
            E+=0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            E += 0.5*A[idx[tuple(y)]]/p - 0.25
    # variational contribution
print('amp finite', np.isfinite(A).all(), 'norm', np.dot(A,A))
