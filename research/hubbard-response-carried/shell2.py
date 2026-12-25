"""closed fillings of 352 orbitals on 8x48: HF energy of swapping whole levels, from the live choice"""
import numpy as np, hubbf as H, mf, pbf, cells as J, itertools
l=H.Lattice(8,48); L=l.L; A=mf.hmf(l,J.MF0,8,-0.5); hu,hd=A[:L,:L],-A[L:,L:]; hm=np.diag(np.diag(hu-hd)/2); e,v=np.linalg.eigh(np.block([[(hu+hd)/2,hm],[hm,(hu+hd)/2]]))
T=np.zeros((L,L)); [np.add.at(T,(np.arange(L),l.nn[:,d]),-1.) for d in range(4)]; T2=np.kron(np.eye(2),T); K=(v*(T2@v)).sum(0); g=np.r_[0,np.flatnonzero(np.diff(e)>1e-6)+1,len(e)]; lev=[(a,b) for a,b in zip(g[:-1],g[1:])]
def dens(ix): a,b=v[:L,ix],v[L:,ix]; return np.array([(a*a).sum(1),(b*b).sum(1),(a*b).sum(1)])
D={z:dens(slice(*z)) for z in lev}; kx=lambda z:[round(float(sum((abs(np.exp(-2j*np.pi*k*np.arange(8)/8)@v[s*L+np.array([np.flatnonzero((l.x==i)&(l.y==y))[0] for i in range(8)]),z[0]:z[1]])**2).sum()/8 for s in (0,1) for y in range(0,16))/ (z[1]-z[0])*3),2) for k in range(5)]
def E(levs): d=sum(D[z] for z in levs); return (8*(d[0]*d[1]-d[2]**2).sum()+sum(K[a:b].sum() for a,b in levs))/L
base=[z for z in lev if z[1]<=348]; r=[]
near=[z for z in lev if z[1]>300 and z[0]<420]; print([(z,round(e[z[0]],3)) for z in near])
for ad in itertools.chain.from_iterable(itertools.combinations([z for z in near if z[0]>=348],k) for k in (1,2)):
    n=sum(b-a for a,b in ad)
    for rm in itertools.chain.from_iterable(itertools.combinations([z for z in near if z[1]<=348],k) for k in (0,1,2)):
        if 348+n-sum(b-a for a,b in rm)==352: S=[z for z in base if z not in rm]+list(ad); r.append((E(S),rm,ad,sum(e[a:b].sum() for a,b in S)))
r.sort(key=lambda z:z[0]); m=min(z[3] for z in r)
for z in r[:14]: print(round(z[0],5),"remove",z[1],"add",z[2],"band energy",round((z[3])/L,5),"kx of added",[kx(q) for q in z[2]])
print(len(r)); r.sort(key=lambda z:z[3])
for z in r[:8]: print("by band",round(z[0],5),z[1],z[2],round(z[3]/L,5))
