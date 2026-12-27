import itertools, numpy as np, pair
L=M=2; N=12; n=6
c=pair.dirac(L,M,1,-1); f=c.f
def psi(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(f[np.ix_(up,dn)]) * (-1)**int(up.sum())
cfgs=[]
for ups in itertools.combinations(range(N), n):
    x=-np.ones(N,int); x[list(ups)]=1; cfgs.append(x)
X=np.array(cfgs)
o,r,er=c.probe(X.astype(np.int32), pair.HOST)
maxd=0; num=den=0; ns=0
for k,x in enumerate(X):
    p=psi(x)
    if abs(p)<1e-10:
        ns+=1; continue
    E=0
    for i,j in zip(c.bi,c.bj):
        i,j=int(i),int(j)
        if x[i]==x[j]: E+=0.25
        else:
            y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
            E += 0.5*psi(y)/p - 0.25
    maxd=max(maxd, abs(E-o[k,2]))
    num += p*p*E; den += p*p
print('nonsingular', len(X)-ns, 'max |EL diff|', maxd, 'exact variational E/N', num/den/N)
