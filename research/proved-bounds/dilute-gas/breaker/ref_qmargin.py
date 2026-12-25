"""Referee program 5: true smallest value of 1-L^2/(q^2 w2 K^) (2D certificates), in 40 digits at the minimum of a grid of step 5e-4 on q in (0,30]; also min |omega| scale, E>0."""
import sys,json,glob
import numpy as np, mpmath as mp
from scipy.special import erfc
mp.mp.dps=40
D="/home/user/open-problems/research/proved-bounds/dilute-gas/"
for f in sorted(glob.glob(D+"certs2d/rs*.json")):
    c=json.load(open(f),parse_float=lambda s:mp.mpf(s)); p=c["p"]; j=max(range(len(p)),key=lambda i:abs(p[i])); p[j]+=1-sum(p); a,b,o,l,cc=(c[k] for k in ("a","b","o","l","c"))
    pr=[(p[i]*p[k],a[i]*a[k]/(a[i]+a[k])) for i in range(len(a)) for k in range(len(a))]; q=np.arange(5e-4,30,5e-4)
    fl=lambda x:float(x); E=sum(fl(x)*erfc(q/(2*fl(y)**.5)) for x,y in pr); W=sum(fl(x)*np.exp(-q*q/4/fl(y)) for x,y in zip(o,b)); L=sum(fl(x)*np.exp(-q*q/4/fl(y)) for x,y in zip(l,cc)); r=1-q**3*L**2/(2*np.pi*E*W**2)
    i=[k for k in range(1,len(q)-1) if r[k]<=r[k-1] and r[k]<r[k+1]]; i=sorted(i,key=lambda k:r[k])[:3]
    def ex(x):
        x=mp.mpf(x); return 1-x**3*mp.fsum(u*mp.exp(-x*x/4/v) for u,v in zip(l,cc))**2/(2*mp.pi*mp.fsum(u*mp.erfc(x/(2*mp.sqrt(v))) for u,v in pr)*mp.fsum(u*mp.exp(-x*x/4/v) for u,v in zip(o,b))**2)
    print(f.split("/")[-1],"smallest margins (q, margin):",[(round(float(q[k]),4),mp.nstr(ex(q[k]),4)) for k in i],"E>0:",bool((E>0).all()),"zeros of omega (sign changes):",int((np.sign(W[1:])!=np.sign(W[:-1])).sum()))
