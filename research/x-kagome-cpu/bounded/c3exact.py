import itertools, numpy as np, pair
from rot import c3_perm
L=2; N=12; n=6
c=pair.dirac(L,L,1,-1); f=c.f
perm=c3_perm(L)

def psi(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(f[np.ix_(up,dn)]) * (-1)**int(up.sum())

def rot(x, p):
    y=np.empty_like(x)
    y[p]=x
    return y

cfgs=[]
for ups in itertools.combinations(range(N), n):
    x=-np.ones(N,int); x[list(ups)]=1; cfgs.append(x)
X=np.array(cfgs)
P=[psi(x) for x in X]
# map config to index
idx={tuple(x):k for k,x in enumerate(X)}

def applyH(amp):
    out=np.zeros_like(amp)
    bonds=list(zip(c.bi.tolist(), c.bj.tolist()))
    for k,x in enumerate(X):
        for i,j in bonds:
            if x[i]==x[j]:
                out[k]+=0.25*amp[k]
            else:
                y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
                out[k]+=0.5*amp[idx[tuple(y)]] - 0.25*amp[k]
    return out

psi0=np.array(P)
psi1=np.array([psi(rot(x, perm)) for x in X])
perm2=perm[perm]
psi2=np.array([psi(rot(x, perm2)) for x in X])
# check rotation of amplitude
print('corr psi0 psi1', np.corrcoef(psi0, psi1)[0,1])
print('max |psi1/psi0| sample', np.round((psi1/np.where(np.abs(psi0)>1e-8,psi0,np.nan))[:8],4))

def energy(amp):
    H=applyH(amp)
    return np.dot(amp, H)/np.dot(amp, amp)/N

print('E psi', energy(psi0))
print('E rot', energy(psi1))
for s1 in (1,-1):
  for s2 in (1,-1):
    amp=psi0 + s1*psi1 + s2*psi2
    print('signs', s1, s2, 'E', energy(amp), 'norm', np.dot(amp,amp))
