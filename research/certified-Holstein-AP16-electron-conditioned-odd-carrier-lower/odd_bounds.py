"""Prospective structural exact interval and cell corrections, no electronic q or score."""
from fractions import Fraction as F
from math import comb,isqrt,lcm
from pathlib import Path
import json
ETA=F(1,8);STEP=F(1,8);ks=range(-8,9)
def exact(*args):
 for x in args:
  if isinstance(x,(tuple,list)):exact(*x)
  else:assert type(x) in (int,F)
def const(x):return F(x),F(x)
def add(a,b):exact(a,b);return a[0]+b[0],a[1]+b[1]
def scale(a,s):exact(a,s);return min(s*a[0],s*a[1]),max(s*a[0],s*a[1])
def mul(a,b):
 exact(a,b);r=[x*y for x in a for y in b];return min(r),max(r)
def inv(a):exact(a);assert a[0]>0;return 1/F(a[1]),1/F(a[0])
def power(a,n):
 if n==0:return const(1)
 if n<0:return power(inv(a),-n)
 if n==2:return (F(0) if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))
 return mul(a,power(a,n-1))
def div(a,b):return mul(a,inv(b))
def deriv(p):return [F(i)*p[i] for i in range(1,len(p))]
def pmul(a,b):
 r=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def peval(p,x):return sum(c*x**i for i,c in enumerate(p))
def bernstein(p,lo,hi):
 n=len(p)-1
 a=[sum(p[k]*comb(k,j)*lo**(k-j)*(hi-lo)**j for k in range(j,n+1)) for j in range(n+1)]
 b=[sum(a[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
 exact(a,b);return min(b),max(b)
H=list(map(F,[0,1,0,-2,0,1]));H1=deriv(H);H2=deriv(H1);H3=deriv(H2)
S=pmul([F(1),F(-1)],H1);S1=deriv(S);S2=deriv(S1)
a=F(3,67);bl=4*sum(a**(2*j+1)/F(2*j+1) for j in range(12));bu=bl+4*a**25/(25*(1-a*a));beta=(bl,bu)
B=10**40;z=isqrt(32*B*B//35);sl=F(z,B);su=F(z+1,B)
assert sl*sl<=F(32,35)<su*su
def expgrid(j):
 m,odd=divmod(j,2);r=F(35,32)**(-m);lo,hi=(r*sl,r*su) if odd else (r,r)
 assert lo*lo<=F(35,32)**(-j)<=hi*hi and lo>0
 return lo,hi
exps={j:expgrid(j) for j in range(-16,17)}
rgrid={};agrid={}
for k in ks:
 x=F(k,8);dd=1+ETA*peval(H,x);assert dd>=F(7,8)
 rgrid[k]=(1-ETA*peval(H,x))/dd;agrid[k]=ETA*peval(S,x)/dd
 assert rgrid[k]>0
data={}
for k in range(-8,8):
 lo,hi=F(k,8),F(k+1,8)
 h=bernstein(H,lo,hi);h=(max(F(-1),h[0]),min(F(1),h[1]))
 h1=bernstein(H1,lo,hi);h2=bernstein(H2,lo,hi);h3=bernstein(H3,lo,hi)
 den=add(const(1),scale(h,ETA));assert den[0]>=F(7,8)
 den1=scale(h1,ETA);den2=scale(h2,ETA);deninv=inv(den)
 rr=mul(add(const(1),scale(h,-ETA)),deninv);assert rr[0]>0
 r1=scale(mul(h1,power(deninv,2)),-2*ETA)
 r2=add(scale(mul(h2,power(deninv,2)),-2*ETA),scale(mul(power(h1,2),power(deninv,3)),4*ETA*ETA))
 s=bernstein(S,lo,hi);s1=bernstein(S1,lo,hi);s2=bernstein(S2,lo,hi)
 A2=scale(add(add(mul(s2,deninv),scale(mul(mul(s1,den1),power(deninv,2)),-2)),add(scale(mul(mul(s,den2),power(deninv,2)),-1),scale(mul(mul(s,power(den1,2)),power(deninv,3)),2))),ETA)
 ex=(exps[k+1][0],exps[k][1]);assert ex[0]>0
 p=mul(ex,rr)
 p2=mul(ex,add(add(r2,scale(mul(beta,r1),-4)),scale(mul(power(beta,2),rr),4)))
 K=max(F(0),-A2[0]);C=STEP*STEP*K/8
 exact(h,h1,h2,h3,den,rr,r1,r2,s,s1,s2,A2,ex,p,p2,K,C)
 data[k]=dict(H=h,H1=h1,H2=h2,H3=h3,den=den,ratio=rr,ratio1=r1,ratio2=r2,S=s,S1=s1,S2=s2,A2=A2,exp=ex,p=p,p2=p2,K=K,C=C)
U={k:max(data[a]['C'] for a in (k-1,k) if a in data) for k in ks}
cells={}
for k in range(-8,8):
 for l in range(-8,8):
  kx=max(F(0),-mul(data[k]['p2'],data[l]['p'])[0]);ky=max(F(0),-mul(data[l]['p2'],data[k]['p'])[0]);c=STEP*STEP*(kx+ky)/8
  exact(kx,ky,c);cells[k,l]=(kx,ky,c)
V={(k,l):max(cells[a,b][2] for a in (k-1,k) for b in (l-1,l) if (a,b) in cells) for k in ks for l in ks}
assert all(U[k]>=data[a]['C'] for k in ks for a in (k-1,k) if a in data)
assert all(all(V[k+i,l+j]>=c for i in (0,1) for j in (0,1)) for (k,l),(_,_,c) in cells.items())
A={k:agrid[k]+U[k] for k in ks}
P={(k,l):exps[k+l][1]*rgrid[k]*rgrid[l]+V[k,l] for k in ks for l in ks}
assert all(v>0 for v in P.values());exact(*A.values(),*P.values())
def serial(x):
 if isinstance(x,dict):return {str(k):serial(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [serial(v) for v in x]
 return str(x)
out=dict(eta=str(ETA),beta=serial(beta),sqrt_B=str(B),sqrt_z=str(z),exp_grid=serial(exps),unary_cells=serial(data),unary_vertex=serial(U),hop_cells=serial(cells),hop_vertex=serial(V),raw_drift=serial(agrid),grid_hop_ratio=serial(rgrid),drift_corrected=serial(A),hop_corrected=serial(P),new_coeff_lcm_bits=lcm(*(x.denominator for x in list(A.values())+list(P.values()))).bit_length())
Path('odd-bounds.json').write_text(json.dumps(out,indent=2)+'\n')
