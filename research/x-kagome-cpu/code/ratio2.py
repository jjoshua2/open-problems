import numpy as np, pair
c=pair.dirac(2,2,1,-1)
x=np.array([-1,-1,1,1,1,1,-1,-1,1,-1,1,-1])
f=c.f
def psi_sorted(x):
    up=np.nonzero(x>0)[0]; dn=np.nonzero(x<0)[0]
    return np.linalg.det(f[np.ix_(up,dn)])
def psi_siteorder(x):
    # columns: down sites in site order? rows up sites
    return psi_sorted(x)
# amplitude with sign of ordering of the two species interleaved? 
# Use Slater: occupied orbitals. Reconstruct orbitals from projector? f = U U.T * N/2 is projector, not orbitals.
# Check sign of det when exchanging two opposite spins: compare with fermion sign.
o,r,e=c.probe(x[None].astype(np.int32), pair.HOST)
for b,(i,j) in enumerate(zip(c.bi,c.bj)):
    i,j=int(i),int(j)
    if x[i]==x[j]: continue
    y=x.copy(); y[i],y[j]=y[j],y[i]
    rr=psi_sorted(y)/psi_sorted(x)
    # sign of moving: number of sites between i and j with...
    print(i,j,'cpp',r[0,b,0],'det',rr,'ratio cpp/det', r[0,b,0]/rr if abs(rr)>1e-12 else None, 'up_is', 'i' if x[i]>0 else 'j')
