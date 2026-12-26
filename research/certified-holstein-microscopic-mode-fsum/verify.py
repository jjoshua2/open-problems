#!/usr/bin/env python3
"""Exact mode-resolved f-sum/third-moment transfer; full oscillator theorem in README.
No simulation, cutoff or optimization. Actual square canonical TDL compatible even P L>=6."""
from fractions import Fraction as F
from math import isqrt,factorial
from itertools import product
from pathlib import Path
import json
D=10**48;O=10**15
def lo(x,s=D):return F((x*s)//1,s)
def hi(x,s=D):return -lo(-x,s)
def sqrtup(x):
 return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def atan(n,k):return sum(F((-1)**j,(2*j+1)*n**(2*j+1))for j in range(k))
PIlo=16*atan(5,30)-4*atan(239,13);PIhi=16*atan(5,31)-4*atan(239,12)
assert F('3.14159265358979323846')<PIlo<PIhi<F('3.14159265358979323847')
def expminus(t):
 # Positive Taylor and directed repeated square, then reciprocal.
 assert 0<t<=4
 y=t/64;a=sum(y**j/factorial(j)for j in range(51))
 b=a+y**51/factorial(51)/(1-y/52)
 a,b=lo(a),hi(b)
 for _ in range(6):a,b=lo(a*a),hi(b*b)
 return lo(1/b),hi(1/a)
def mm(A,B):return [[sum(x*y for x,y in zip(a,b))for b in zip(*B)]for a in A]
def sub(A,B):return [[x-y for x,y in zip(a,b)]for a,b in zip(A,B)]
def scal(A,k):return [[k*x for x in a]for a in A]
def comm(A,B):return sub(mm(A,B),mm(B,A))
# Literal graph controls: both self-inverse modes, square compatible even L>=6.
def geom(L,qx,qy):
 coords=list(product(range(L),repeat=2));V=len(coords)
 h=[[-1 if (min((a-c)%L,(c-a)%L)+min((b-d)%L,(d-b)%L))==1 else 0 for c,d in coords]for a,b in coords]
 f=[(-1)**(qx*x+qy*y)for x,y in coords]
 Z=qx+qy;zp=2*Z;w4={0:0,2:6,4:36}[zp]
 # Unnormalized real Lmat=[h,f]; physical current j=i Lmat/sqrt V.
 Delta=[[f[i]*h[i][j]*f[j]-h[i][j]for j in range(V)]for i in range(V)]
 Lmat=[[h[i][j]*(f[j]-f[i])for j in range(V)]for i in range(V)]
 D2=mm(Delta,Delta);D4=mm(D2,D2)
 assert all(D2[i][i]==4*zp and D4[i][i]==16*w4 for i in range(V))
 assert all(sum(abs(x)for x in row)==2*zp for row in Delta)
 assert scal(mm(Lmat,Lmat),-1)==D2
 assert scal(comm(Lmat,comm(h,Lmat)),-1)==scal(mm(D2,Delta),2)
 # Each nonzero Lmat edge joins opposite sign parity; D2 preserves sign.
 assert all((not Lmat[i][j] or f[i]!=f[j])and(not D2[i][j] or f[i]==f[j])for i in range(V)for j in range(V))
 assert sum(f)==(V if zp==0 else 0)
 return dict(L=L,q=[qx,qy],V=V,z_active=zp,w4_return=w4,diag_delta2=4*zp,diag_delta4=16*w4)
controls=[geom(6,0,0),geom(6,1,0),geom(6,0,1),geom(6,1,1)]
# Verify actual source IDs and exact prior fields; square n=.5 g1, n1 g.7, t=w=1.
R=json.loads(Path('prior_square.json').read_text());official=json.loads(Path('official.json').read_text())
meta={F(str(x['actual']['n'])):json.loads(x['source'])for x in official if x['path'].startswith('tdl/Holstein/')}
sha={F(str(x['actual']['n'])):x['pin']for x in official if x['path'].startswith('tdl/Holstein/')}
assert len(R)==12 and set(meta)=={F(1,2),F(1)}
out=[]
for r in R:
 n,g,T=map(F,[r['n'],r['g'],r['T']]);p=meta[n];assert F(str(p['params']['g']))==g and p['params']['w']==1 and p['boundary']=='TDL'
 beta=1/T;k=F(r['atomic_upper_gap_lower']);assert k>=0
 vU=n*(2-n);ql,qh=expminus(beta)
 # Local <X_i²> ≤ coth(βω/2)+4g²v/ω²; ω=1. Bound used in third moment.
 local_X2=hi((1+qh)/(1-qh)+4*g*g*vU)
 XR=sqrtup(local_X2)
 for z,w4,mode in [(2,6,'stripe'),(4,36,'checkerboard')]:
  # Norm plus exact return walk count: h kinetic <=16 sqrt(z w4), phonon <=8g(z+sqrt(w4))*XR.
  M=hi(16*sqrtup(F(z*w4))+8*g*(z+sqrtup(F(w4)))*XR)
  F0=z*k # fsum mass (4z/4) k, C4 invariant actual square
  if F0:
   chi=F0*F0/M
   vSpec=F0/(2*sqrtup(M/F0))
   # q-resolved all positive Matsubara lower through |j|=8, and exact Abel occupation lower.
   vM=T*chi;C0=2*g*T*chi;C=C0;X0=4*g*g*T*chi;X=X0;Y=F(0)
   G1=F(0)
   for j in range(1,9):
    nl=2*PIlo*j*T;nh=2*PIhi*j*T;den=1+nh*nh
    gj=F0*F0/(M+F0*nh*nh)
    if j==1:G1=gj
    vM+=2*T*gj
    C+=4*g*T*gj/den
    X+=8*g*g*T*gj/(den*den)
    Y+=8*g*g*T*nl*nl*gj/(den*den)
   excess=g*g*beta*chi*ql/(1-ql)**2
   # independent β-weight if tighter positive spectral inequality, no add budget
   v=max(vSpec,vM)
  else:chi=vSpec=vM=v=C0=C=X0=X=Y=excess=G1=F(0)
  # Primary bounds outward to fifteen decimals; small nonwins zero preserved.
  row=dict(id=p['instance_id'],raw=sha[n],T=str(T),n=str(n),g=str(g),q=[1,0]if mode=='stripe' else [1,1],mode=mode,z_active=z,closed4=w4,k_lower=str(k),F_lower=str(F0),local_X2_upper=str(hi(local_X2,O)),M3_upper=str(hi(M,O)),chi_lower=str(lo(chi,O)),G1_lower=str(lo(G1,O)),structure_lower=str(lo(v,O)),structure_spectral_lower=str(lo(vSpec,O)),structure_partial_matsubara_lower=str(lo(vM,O)),C_magnitude_lower=str(lo(C,O)),C_zero_mode_lower=str(lo(C0,O)),X_enhancement_lower=str(lo(X,O)),X_zero_mode_lower=str(lo(X0,O)),Y_suppression_lower=str(lo(Y,O)),occupation_excess_lower=str(lo(excess,O)),strict=lo(chi,O)>0)
  assert (F0>0)==row['strict']
  if row['strict']:assert all(F(row[x])>0 for x in ('chi_lower','structure_lower','C_magnitude_lower','X_enhancement_lower','Y_suppression_lower','occupation_excess_lower'))
  out.append(row)
assert len(out)==24 and sum(x['strict']for x in out)==18
print(json.dumps({'controls':controls,'rows':out},sort_keys=True,indent=1))
