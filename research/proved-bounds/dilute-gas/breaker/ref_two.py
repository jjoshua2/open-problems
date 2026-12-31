"""Referee program 7: two electrons (centre of mass at rest) in the periodic cell, plane-wave matrix of the relative motion
H = k^2 + v(k-k') + xi, singlet = even states.  The lowest eigenvalue is a variational UPPER bound of E0 (cut-off), it must lie above 2*floor.
Lengths in bohr at the real rs: tests the units, the self term and the split of the kinetic energy at once."""
import sys,json,glob,re,math
import numpy as np
from scipy.linalg import eigh
sys.path.insert(0,"/home/user/open-problems/research/proved-bounds/dilute-gas/breaker")
from ref_local import cell,lattice,Ew,Local,pi
D="/home/user/open-problems/research/proved-bounds/dilute-gas/"
def two(lat,rs,nk):
    A=cell(lat,2)*rs; dim=len(A); om=abs(np.linalg.det(A)); B=2*pi*np.linalg.inv(A).T
    cut=nk; K=lattice(B,cut*np.linalg.norm(B[0])); 
    # even combinations: keep one of k,-k
    keep=[tuple(np.round(k@np.linalg.inv(B)).astype(int)) for k in K]; half=[m for m in keep if m>=tuple(-x for x in m)]; k=np.array(half)@B
    def v(q2): return np.where(q2>1e-14,(4*pi/np.maximum(q2,1e-300) if dim==3 else 2*pi/np.sqrt(np.maximum(q2,1e-300)))/om,0)
    d=((k[:,None]-k)**2).sum(-1); s=((k[:,None]+k)**2).sum(-1); z=(k**2).sum(1)<1e-14; nrm=np.where(z,1/math.sqrt(2),1.0)
    H=(v(d)+v(s))*nrm[:,None]*nrm+np.diag((k**2).sum(1)); return (eigh(H,eigvals_only=True,subset_by_index=[0,0])[0]+Ew(A).xi)/2,len(k)
for cd,lats,nk in (("certs",("sc","bcc","fcc","rect-3x3x2"),6.2),("certs2d",("square","triangular"),14.2)):
    for f in sorted(glob.glob(D+cd+"/rs*.json"),key=lambda s:float(re.search(r"rs([\d.]+)\.json",s).group(1))):
        rs=float(re.search(r"rs([\d.]+)\.json",f).group(1)); o=[]
        for lat in lats:
            if cd=="certs" and lat!="sc" and rs not in (10,30,100): continue
            e,nb=two(lat,rs,nk); fl=Local(f,cell(lat,2),2).floor/rs; o.append("%s E/N*rs %.6f floor*rs %.6f %s"%(lat,e*rs,fl*rs,"ok" if e>fl else "VIOLATED"))
        print(cd,"rs",rs,"basis",nb,"; ".join(o),flush=True)
