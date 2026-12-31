"""Beryllium with eCEPP and core polarization: the partial-wave state of two.py as natural orbitals on a spline grid."""
import sys,json; sys.path[:0]=['path/to/verifier','.']
import numpy as np
from scipy.interpolate import make_interp_spline, PPoly, BSpline
import two, math
from qrec_verify import atoms as A, instance as I
name,L,m,K=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),0.7
es,c,orb,rf=two.solve(A.molecule_of(I.load(name)),L,m); print(es)
# orbitals as functions: refit from the quadrature points, where they are exact
deg=7; R=28.0; b=np.concatenate([[0],np.geomspace(0.12,R,m-deg+2)]); kn=np.concatenate([[0]*deg,b,[R]*deg]); nb=len(kn)-deg-1
f=[BSpline(kn,np.eye(nb)[i],deg) for i in range(1,nb-1)]; B=np.array([g(rf) for g in f]).T
h=0.02; tk=np.arange(0,int(np.arcsinh(22/0.3)/h)+1)*h; r=0.3*np.sinh(tk); r[0]=1e-6; X=np.array([g(r) for g in f]).T/r[:,None]
G,sig,ls=[],[],[]
for l in range(L+1):
    s,u=np.linalg.eigh((c[l]+c[l].T)/2); keep=np.abs(s)>1e-8*np.abs(c).max()
    co=np.linalg.lstsq(B,orb[l].T,rcond=None)[0]
    for k in np.nonzero(keep)[0]:
        g=(X@(co@u[:,k]))*np.exp(K*r); G.append(g); sig.append(s[k]*np.sqrt((2*l+1))); ls.append(l)
br=None; C=[]
for g in G:
    p=PPoly.from_spline(make_interp_spline(tk,g,k=5)); q=np.diff(p.x)>0; Q=PPoly(p.c[:,q],np.r_[p.x[:-1][q],tk[-1]])
    C.append([ (Q(tk[:-1]) if d==0 else Q.derivative(d)(tk[:-1]))/math.factorial(d) for d in range(5,-1,-1)])
C=np.transpose(np.array(C),(1,2,0)); print(C.shape)
np.savez('p.npz',c=C,s=np.array(sig),l=np.array(ls,float),h=np.array([h]),k=np.array([K]),top=np.array([tk[-1]-1e-9])); json.dump({'instance':name,'energy':es[-1]},open('exact.json','w'))
