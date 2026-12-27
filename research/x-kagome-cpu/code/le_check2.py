import itertools, numpy as np, pair
L=M=2; N=12; n=6
c = pair.dirac(L,M,1,-1)
bonds = list(zip(c.bi.tolist(), c.bj.tolist()))
f = c.f
def psi(x):
    up = np.nonzero(x>0)[0]; dn = np.nonzero(x<0)[0]
    return np.linalg.det(f[np.ix_(up, dn)])
cfgs=[]
for ups in itertools.combinations(range(N), n):
    x=-np.ones(N,int); x[list(ups)]=1; cfgs.append(x)
X=np.array(cfgs,np.int32)
o,r,e=c.probe(X,pair.HOST)
diffs=[]
for k,x in enumerate(X):
    p=psi(x)
    if abs(p)<1e-8: continue
    E=0.0
    for i,j in bonds:
        if x[i]==x[j]: E+=0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            E += 0.5*psi(y)/p - 0.25
    diffs.append((abs(E-o[k,2]), abs(p), E, o[k,2]))
diffs=np.array(diffs)
print('n', len(diffs), 'max', diffs[:,0].max(), 'median', np.median(diffs[:,0]))
print('max among |psi|>1e-3', diffs[diffs[:,1]>1e-3][:,0].max())
print('max among |psi|>1e-6', diffs[diffs[:,1]>1e-6][:,0].max())
big=diffs[np.argsort(-diffs[:,0])[:5]]
print(big)
