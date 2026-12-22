"""Find near-hexagonal commensurate cells and real twists with a full frontier."""
import numpy as np,json
from pathlib import Path
from itertools import product
from scipy.special import jv
a=np.sqrt(2*np.pi/np.sqrt(3))*np.array([[1.,0],[.5,np.sqrt(.75)]])
def reduced(U):
    U=U.copy()
    for _ in range(50):
        B=U@a
        if B[1]@B[1]<B[0]@B[0]-1.e-9:U=U[[1,0]];continue
        h=B[1]@B[0]/(B[0]@B[0])
        if abs(h)<=.5+1.e-9:break
        U[1]-=round(h)*U[0]
    if np.linalg.det(U)<0:U[1]*=-1
    return U
def scan(n):
    out=[];seen=set()
    for l in range(1,n+1):
        if n%l:continue
        for k in range(l):
            U=reduced(np.array([[l,0],[k,n//l]]));B=U@a
            lens=np.linalg.norm(B,axis=1);packing=lens[0]/(np.linalg.norm(a[0])*np.sqrt(n))
            if packing<.90:continue
            recip=2*np.pi*np.linalg.inv(B.T)
            # Spin rows represented by mod-2 covectors on the original triangular lattice.
            rows=[list(z) for z in [(1,0),(0,1),(1,1)] if not np.any((U@z)%2)]
            for t in [(1,0),(0,1),(1,1)]:
                nmax=int(np.ceil(3*np.linalg.norm(B,axis=1).max()/(2*np.pi)))+2
                v=(np.array(list(product(range(-nmax,nmax+1),repeat=2)))+.5*np.array(t))@recip
                k2=(v*v).sum(1);ix=np.argsort(k2);m=n//2
                gap=k2[ix[m]]-k2[ix[m-1]]
                if gap<1.e-9:continue
                assert k2[ix[m]]<9
                w=v[ix[:m]];d=w[:,None]-w[None]
                z=3.6*np.linalg.norm(d,axis=2);key=tuple(np.sort(z.ravel()).round(6))
                if key in seen:continue
                seen.add(key)
                F=48*3.6**4*jv(6,z)/np.where(z==0,1,z)**4/(1.8**2*.75**3)
                q=2/(n*n)*(F*np.exp(2j*np.arctan2(d[:,:,1],d[:,:,0]))).sum()
                out.append(dict(N=n,cell=U.tolist(),twistHalves=t,spinRowOptions=rows,packing=packing,gapK2=gap,freeQ=abs(q)))
    return sorted(out,key=lambda a:a['freeQ'])
if __name__=='__main__':
    ans={n:scan(n) for n in [36,48,52,60,64,72,76,84,96,100,108,112,116,120,128,144]}
    Path('joint/data/cells.json').write_text(json.dumps(ans,indent=1)+'\n')
    for n,L in ans.items():
        if L:print(n,len(L),L[0])
