from fractions import Fraction as F
from itertools import product,permutations
from math import floor
def expI(x):
 if x<0:
  a,b=expI(-x); return 1/b,1/a
 t=s=F(1)
 for k in range(1,121):t=t*x/k;s+=t
 return s,s+(t*x/121)/(1-x/122)
def logunit(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);t=z;s=F()
 for k in range(80):s+=t/(2*k+1);t*=z*z
 return 2*s,2*(s+t/(161*(1-z*z)))
def logI(x):
 assert x>=1;k=0
 while x>2:x/=2;k+=1
 a,b=logunit(x);c,d=logunit(F(2));return a+k*c,b+k*d
# Quantize exp bounds to modest rational denominator to avoid huge atanh rationals.
def rd(x):return F(floor(x*10**48),10**48)
def ru(x):return -rd(-x)
def local(r,b,k):
 js=[F(0),F(1)] if r==2 else [F(1,2),F(3,2)]
 out=[]
 for j in js:
  l,h=expI(-b*j/2);p,q=expI(b*(j+1)/2)
  zlo=(2*(j+1)*l+2*j*p)/(2*j+1);zhi=(2*(j+1)*h+2*j*q)/(2*j+1)
  a=logI(max(F(1),rd(zlo)))[0];c=logI(ru(zhi))[1]
  out.append((a-k*j*(j+1),c-k*j*(j+1)))
 return max(x for x,y in out)+3*r*k/4,max(y for x,y in out)+3*r*k/4
def geom(L):
 N=L*L
 def idx(x,y,s):return s*N+(x%L)*L+y%L
 def ed(a,b):return tuple(sorted([a,b]))
 # Generate direct loops of all B roots (three A leaves).
 E=[];E2=set();A=[];B=[]
 for x,y in product(range(L),repeat=2):
  root=idx(x,y,1); q=[idx(x,y,0),idx(x+1,y,0),idx(x,y+1,0)]
  assert max(q)<root; B.append((root,q));E.extend([ed(root,a) for a in q])
  if x and y:
   root=idx(x,y,0);q=[idx(x-1,y,0),idx(x,y-1,0)];assert max(q)<root;A.append((root,q))
  for s in [0,1]:
   for dx,dy in [(1,0),(0,1),(1,-1)]:E2.add(ed(idx(x,y,s),idx(x+dx,y+dy,s)))
 E=set(E);assert len(E)==3*N and len(E2)==6*N
 import itertools
 for r,q in A:assert all(ed(r,a) in E2 for a in q) and ed(*q) in E2
 for r,q in B:assert all(ed(r,a) in E for a in q) and all(ed(a,b) in E2 for a,b in itertools.combinations(q,2))
 # Translation plus dihedral orientations transitive on both edge classes.
 D=[(0,0),(-1,0),(0,-1)]
 def orbit(a,b):
  out=set()
  for p in permutations(D):
   u=(p[0][0]-p[1][0],p[0][1]-p[1][1]);v=(p[0][0]-p[2][0],p[0][1]-p[2][1])
   assert abs(u[0]*v[1]-u[1]*v[0])==1
   for flip in [0,1]:
    for dx,dy in product(range(L),repeat=2):
     def im(z):
      x,y,s=z
      if flip:x,y,s=-x,-y,1-s
      return idx(u[0]*x+v[0]*y+s*p[0][0]+dx,u[1]*x+v[1]*y+s*p[0][1]+dy,s)
     out.add(ed(im(a),im(b)))
  return out
 assert orbit((0,0,0),(0,0,1))==E
 assert orbit((0,0,0),(1,0,0))==E2
 f=F(len(A),N)
 counts=[F(sum(len(q)for r,q in A),len(E2)),F(sum(len(q)*(len(q)-1)//2 for r,q in A),len(E2)),F(sum(len(q)for r,q in B),len(E)),F(sum(len(q)*(len(q)-1)//2 for r,q in B),len(E2))]
 assert counts==[f/3,f/6,1,F(1,2)]
 print("independent geometry",L,len(A),len(B),list(map(str,counts)))
for L in [6,8,9]:geom(L)
for J,alpha,U,b3,b2,k2,T,Told,b0 in [('.25','-.422','-.426719952','2.32','.4','.02','.012833','.009840798','2.04'),('.3','-.4145','-.417390351','1.96','.64','.06','.007039','.005763951','1.63')]:
 J,alpha,U,b3,b2,k2,T,Told,b0=map(F,(J,alpha,U,b3,b2,k2,T,Told,b0))
 k3=J*b3-(b2+k2)/3
 x,y=local(2,b2,k2),local(3,b3,k3)
 slo=(x[0]+y[0])/2+b3*alpha;shi=(x[1]+y[1])/2+b3*alpha
 assert alpha-U-T*shi>0 and alpha-U-(T+F(1,10**6))*slo<0 and 1-T*b3>0
 p,q=local(3,b0,b0*J);l2,h2=logunit(F(2));a=(p+l2)/2+b0*alpha;b=(q+h2)/2+b0*alpha
 if J==F(1,4):assert alpha-U-Told*b>0
 else:assert alpha-U-Told*a<0
 print("independent",J,"cap",float(slo),float(shi),"strict margin low",float(alpha-U-T*shi),"next grid upper margin",float(alpha-U-(T+F(1,10**6))*slo),"rank3",float((alpha-U)/a),float((alpha-U)/b),"slope",float(1-T*b3))
