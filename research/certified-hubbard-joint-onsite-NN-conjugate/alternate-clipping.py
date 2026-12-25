import itertools as it,json,sys
from fractions import Fraction as F
def vertices(A):
 out=set()
 for (a,b,c),(x,y,z) in it.combinations(A,2):
  det=a*y-b*x
  if not det:continue
  d=(c*y-b*z)/det;C=(a*z-c*x)/det
  if all(u*d+v*C>=w for u,v,w in A):out.add((d,C))
 assert out
 return sorted(out)
def calc(A,n):
 vs=vertices(A);ds=[v[0]for v in vs];cs=[v[1]for v in vs];Bm=min(c-4*d for d,c in vs);Bp=max(c+4*d for d,c in vs)
 T=n-n*n+2*max(ds)
 # exact max of min(T, Fourier bound), piecewise affine. Need line split intersections.
 def max_min(k,a,b,c): # min(T(d), (a*d+b*C+c)/k)
  T0=n-n*n
  line=(2*k-a,-b,c-k*T0)
  extra=[]
  if line[0] or line[1]:
   for A1 in (A+[line],A+[tuple(-v for v in line)]):
    try:extra+=vertices(A1)
    except AssertionError:pass
  return max(min(T0+2*d,(a*d+b*C+c)/k)for d,C in set(vs+extra))
 # T= n−n²+2d, Fourier checker bound (2n+4d−C)/4, lowγ (C+4d+2n−4n²)/3
 checker=max_min(F(4),F(4),F(-1),2*n);near0=max_min(F(3),F(4),F(1),2*n-4*n*n);nearstag=max_min(F(3),F(4),F(-1),2*n)
 g=min(2*n+4*d-C for d,C in vs)
 return dict(vertices=len(vs),Dlo=min(ds),Dhi=max(ds),Clo=min(cs),Chi=max(cs),Bminus_min=Bm,Bplus_max=Bp,checker_M2=checker,low_q_mass=near0,nearstag_mass=nearstag,gradient2=g)
def base(row):
 n=F(row['n']);U=F(row['U']);dm=F(row['Dmin']);dM=F(row['Dmax']);E=F(row['E_upper']);l,h=map(F,row['C_interval']);r=(-E+U*dm)**2/16
 A=[(1,0,dm),(-1,0,-dM),(0,1,l),(0,-1,-h),(4,1,4*n-2),(4,-1,-2*n+r),(0,-1,-4*n)]
 return [(F(a),F(b),F(c))for a,b,c in A]

# Independent sequential polygon clipping from full rectangular d,C bounds.
def clip(P,h):
 a,b,c=h
 if not P:return []
 out=[]
 for s,t in zip(P,P[1:]+P[:1]):
  f=a*s[0]+b*s[1]-c;g=a*t[0]+b*t[1]-c
  if f>=0:out.append(s)
  if (f<0<g)or(g<0<f):
   w=f/(f-g);out.append(tuple((1-w)*u+w*v for u,v in zip(s,t)))
 # sort? preserve boundary walk, remove exact duplicates
 return list(dict.fromkeys(out))
import random
rng=random.Random(740)
for i in range(200):
 n=F(rng.randint(1,9),10);A=[(F(1),F(0),F(0)),(F(-1),F(0),-n/2),(F(0),F(1),F(0)),(F(0),F(-1),-4*n)]
 P=[(F(0),F(0)),(n/2,F(0)),(n/2,4*n),(F(0),4*n)]
 center=(n/4,2*n)
 for k in range(8):
  a,b=F(rng.randint(-6,6)),F(rng.randint(-6,6));c=a*center[0]+b*center[1]-F(rng.randint(0,7),10)
  if a or b:A.append((a,b,c));P=clip(P,(a,b,c))
 assert P
 r=calc(A,n)
 assert min(p[0]for p in P)==r['Dlo'] and max(p[0]for p in P)==r['Dhi']
 assert min(p[1]for p in P)==r['Clo'] and max(p[1]for p in P)==r['Chi']
 T=lambda p:n-n*n+2*p[0]
 for k,a,b,c,key in [(F(4),F(4),F(-1),2*n,'checker_M2'),(F(3),F(4),F(1),2*n-4*n*n,'low_q_mass'),(F(3),F(4),F(-1),2*n,'nearstag_mass')]:
  W=lambda p:(a*p[0]+b*p[1]+c)/k
  line=(2*k-a,-b,c-k*(n-n*n));Q=clip(P,line)+clip(P,tuple(-x for x in line))
  assert max(min(T(p),W(p))for p in Q)==r[key]
print('Independent exact sequential clipping: 200 adversarial polygons, all three piecewise-affine max-min outputs and d,C endpoints PASS')
