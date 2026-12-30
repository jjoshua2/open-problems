from fractions import Fraction as F
from math import comb,isqrt,lcm
from itertools import product
from pathlib import Path
import json
p=json.loads(Path('../ap16_coherent_odd_design/odd-bounds.json').read_text())
eta=F(1,8);step=F(1,8);ks=range(-8,9)
H=[0,1,0,-2,0,1];H1=[1,0,-6,0,5];H2=[0,-12,0,20];H3=[-12,0,60]
S=[1,-1,-6,6,5,-5];S1=[-1,-12,18,20,-25];S2=[-12,36,60,-100]
def ev(c,x):return sum(a*x**i for i,a in enumerate(c))
# Independent Bernstein conversion via exact evaluation matrix at n+1 nodes
# rather than direct power->Bernstein transform.
def bern(c,L,U):
 n=len(c)-1
 a=[]
 for i in range(n+1):
  t=F(i,n) if n else F(0)
  a.append([F(comb(n,j))*t**j*(1-t)**(n-j) for j in range(n+1)]+[ev(c,L+(U-L)*t)])
 for i in range(n+1):
  k=next(k for k in range(i,n+1) if a[k][i]);a[i],a[k]=a[k],a[i]
  z=a[i][i];a[i]=[x/z for x in a[i]]
  for k in range(n+1):
   if k!=i:
    z=a[k][i];a[k]=[x-z*y for x,y in zip(a[k],a[i])]
 v=[row[-1] for row in a]
 return min(v),max(v)
def mul(*ints):
 vs=[F(1)]
 for x in ints:vs=[a*b for a,b in product(vs,x)]
 return min(vs),max(vs)
def add(*ints):return sum(x[0] for x in ints),sum(x[1] for x in ints)
def scale(a,c):return mul(a,(F(c),F(c)))
def sq(a):return (F(0) if a[0]<=0<=a[1] else min(t*t for t in a),max(t*t for t in a))
def ir(a):assert a[0]>0;return 1/F(a[1]),1/F(a[0])
def const(a):return F(a),F(a)
a=F(3,67);bl=sum(4*a**(2*j+1)/(2*j+1) for j in range(12));bu=bl+4*a**25/(25*(1-a*a));beta=bl,bu
B=10**40;z=isqrt(32*B*B//35);lo,hi=F(z,B),F(z+1,B)
assert lo*lo<F(32,35)<hi*hi
exp={}
for j in range(-16,17):
 m,odd=divmod(j,2);v=F(35,32)**(-m);exp[j]=scale((lo,hi),v) if odd else const(v)
 assert exp[j][0]**2<=F(35,32)**(-j)<=exp[j][1]**2
 if not odd:assert exp[j][0]==exp[j][1]
data={};rgrid={};agrid={}
for k in ks:
 x=F(k,8);v=ev(H,x);den=1+eta*v;assert den>=F(7,8)
 rgrid[k]=(1-eta*v)/den;agrid[k]=eta*ev(S,x)/den;assert rgrid[k]>0
for k in range(-8,8):
 a,b=F(k,8),F(k+1,8)
 h=bern(H,a,b);h=max(F(-1),h[0]),min(F(1),h[1])
 h1,h2,h3=[bern(x,a,b) for x in (H1,H2,H3)]
 s,s1,s2=[bern(x,a,b) for x in (S,S1,S2)]
 den=add(const(1),scale(h,eta));assert den[0]>=F(7,8)
 inv=ir(den);inv2=sq(inv);inv3=mul(inv2,inv)
 den1=scale(h1,eta);den2=scale(h2,eta)
 r=mul(add(const(1),scale(h,-eta)),inv);assert r[0]>0
 r1=scale(mul(h1,inv2),-2*eta)
 r2=add(scale(mul(h2,inv2),-2*eta),scale(mul(sq(h1),inv3),4*eta*eta))
 # Intermediates grouped as sums of mathematically exact endpoint intervals.
 A2=scale(add(mul(s2,inv),scale(mul(s1,den1,inv2),-2),scale(mul(s,den2,inv2),-1),scale(mul(s,sq(den1),inv3),2)),eta)
 ex=(exp[k+1][0],exp[k][1]);P=mul(ex,r)
 P2=mul(ex,add(r2,scale(mul(beta,r1),-4),scale(mul(sq(beta),r),4)))
 K=max(F(0),-A2[0]);C=step*step*K/8
 data[k]=dict(H=h,H1=h1,H2=h2,H3=h3,den=den,ratio=r,ratio1=r1,ratio2=r2,S=s,S1=s1,S2=s2,A2=A2,exp=ex,p=P,p2=P2,K=K,C=C)
U={k:max(data[a]['C'] for a in (k-1,k) if a in data) for k in ks};cells={}
for k,l in product(range(-8,8),repeat=2):
 Kx=max(F(0),-mul(data[k]['p2'],data[l]['p'])[0]);Ky=max(F(0),-mul(data[l]['p2'],data[k]['p'])[0])
 cells[k,l]=(Kx,Ky,step*step*(Kx+Ky)/8)
V={(k,l):max(cells[a,b][2] for a,b in product((k-1,k),(l-1,l)) if (a,b) in cells) for k,l in product(ks,repeat=2)}
assert all(U[k]>=data[a]['C'] for k in ks for a in (k-1,k) if a in data)
assert all(min(V[k+i,l+j] for i,j in product((0,1),repeat=2))>=v[2] for (k,l),v in cells.items())
A={k:agrid[k]+U[k] for k in ks};P={(k,l):exp[k+l][1]*rgrid[k]*rgrid[l]+V[k,l] for k,l in product(ks,repeat=2)}
assert all(x>0 for x in P.values())
def ser(x):
 if isinstance(x,dict):return {str(k):ser(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return list(map(ser,x))
 assert type(x) in (int,F);return str(x)
out=dict(eta=str(eta),beta=ser(beta),sqrt_B=str(B),sqrt_z=str(z),exp_grid=ser(exp),unary_cells=ser(data),unary_vertex=ser(U),hop_cells=ser(cells),hop_vertex=ser(V),raw_drift=ser(agrid),grid_hop_ratio=ser(rgrid),drift_corrected=ser(A),hop_corrected=ser(P),new_coeff_lcm_bits=lcm(*(x.denominator for x in list(A.values())+list(P.values()))).bit_length())
assert out==p
Path('odd-bounds.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS alternate exact Bernstein evaluation-matrix conversion; all 16 unary,256 pair cells,17+289 vertices, all directed factors and coefficients; LCM bits',out['new_coeff_lcm_bits'])
