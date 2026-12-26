import sys,json,base64,zlib,struct
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
rows,ws=json.load(sys.stdin)
# literal CAR separately annihilate and create with prefix sign
def action(s,k,creation):
 if bool(s>>k&1)==creation:return None
 return s^(1<<k), (-1)**((s%2**k).bit_count())
def disp(e,L):
 i,j=e
 return tuple(sorted((abs(i%L-j%L),abs(i//L-j//L))))
types=[(0,1),(0,3),(1,2),(2,3)]
def cyc(k):
 k=k%8;return tuple((1 if k<4 else -1) if j==k%4 else 0 for j in range(4))
def mul(a,b):
 return tuple(sum((a[i]*b[j]*(1 if i+j<4 else -1) for i,j in product(range(4),repeat=2) if (i+j)%4==t),F(0)) for t in range(4))
def sumc(xs):return tuple(map(sum,zip(*xs)))
def q(a,b=0):return (F(a),F(b),F(0),-F(b))
for row,w in zip(rows,ws):
 assert w['Q']==24 and w['alpha']==w['q']==100000
 v=struct.unpack('<12870i',zlib.decompress(base64.b64decode(row['trial'])))
 st=[sum(2**i for i in S) for S in combinations(range(16),8)]
 d=dict(zip(st,v));norm=sum(i*i for i in v)
 def zval(s,Z):return __import__('math').prod(2*(s>>i&1)-1 for i in Z)
 def hop(H,Z):
  i,j=H
  # orientation j→i only; real symmetric expectation multiply by2
  ans=0
  for s,c in d.items():
   u=action(s,j,False)
   if u is None:continue
   t=action(u[0],i,True)
   if t is None:continue
   ans-=2*c*d[t[0]]*u[1]*t[1]*zval(s,Z)
  return ans
 a=0
 for k,h,z,c in w['coeff']:
  assert k in ('K','Z')
  a+=c*(sum(u*u*zval(s,z) for s,u in d.items()) if k=='Z' else hop(h,z))
 E=F(a,4*w['q']*norm);assert E==F(row['local_rayleigh'])
 slopes=[]
 for ty in types:
  edges=[e for e in combinations(range(16),2) if disp(e,4)==ty]
  # independent coverage: translate open edges and swap axis
  count=Counter()
  for i,j in edges:
   for swap in [0,1]:
    A=(i%4,i//4);B=(j%4,j//4)
    if swap:A=A[::-1];B=B[::-1]
    for x,y in product(range(8),repeat=2):
     c=(A[0]+x)%8+8*((A[1]+y)%8);e=(B[0]+x)%8+8*((B[1]+y)%8)
     count[tuple(sorted((c,e)))]+=1
  assert len(set(count.values()))==1
  m=len(count)//128;assert m==1 if ty[0]==0 else m==2
  assert next(iter(count.values()))*len(count)==128*len(edges)
  slope=F(2*m*sum(hop(e,[]) for e in edges),len(edges)*norm)
  slopes.append(slope)
  # derive Fourier eigen by paired literal directed displacements from graph vertex0
  shifts=[(b%8,b//8) if a==0 else (a%8,a//8) for a,b in count if a==0 or b==0]
  assert len(shifts)==4*m
  for x,y in product(range(8),repeat=2):
   pass
  spec=[tuple(-t for t in sumc(cyc(x*i+y*j) for i,j in shifts)) for x,y in product(range(8),repeat=2)]
  p=[q(*u) for u in row['p']]
  assert sumc(mul(u,e) for u,e in zip(p,spec))==q(64*slope)
  print(w['V'],ty,len(edges),len(count),next(iter(count.values())),slope)
 assert slopes==list(map(F,row['slopes'])) and sumc(p)==q(32)
 # exact order test without approximate sqrt: sign a+b√2 using square comparison
 def nonneg(a,b):
  if a>=0 and b>=0:return True
  if a<0 and b<0:return False
  return a*a>=2*b*b if a>=0 else 2*b*b>=a*a
 assert all(nonneg(u[0],u[1]) and nonneg(1-u[0],-u[1]) for u in p)
 cap=F(2,w['Q'])*E+F(w['V'],2)
 assert cap==F(row['overall_upper']) and cap<F(row['old'])+F(1,1000)
 print("CAP",w['V'],cap,"gain cap",cap-F(row['old']))
