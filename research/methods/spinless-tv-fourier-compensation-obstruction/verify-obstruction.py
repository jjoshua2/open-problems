import json,sys,base64,zlib,struct
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
TYPES=[(0,1),(0,3),(1,2),(2,3)]
def dtype(a,b,L):
 return tuple(sorted((abs(a%L-b%L),abs(a//L-b//L))))
# Exact field arithmetic Q(sqrt(2)).
def pair(x):return (F(x),F(0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def sub(a,b):return add(a,neg(b))
def mul(a,b):return (a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
 d=b[0]*b[0]-2*b[1]*b[1];assert d
 return mul(a,(b[0]/d,-b[1]/d))
zero=pair(0);one=pair(1)
s0=F(1414213562373095,10**15);s1=F(1414213562373096,10**15);assert s0*s0<2<s1*s1
def bounds(a):return (a[0]+a[1]*(s0 if a[1]>=0 else s1),a[0]+a[1]*(s1 if a[1]>=0 else s0))
def fl(a):return float(a[0])+float(a[1])*2**.5
def sump(seq):
 v=zero
 for x in seq:v=add(v,x)
 return v
cos=[pair(1),(F(0),F(1,2)),zero,(F(0),F(-1,2)),pair(-1),(F(0),F(-1,2)),zero,(F(0),F(1,2))]
spec=[[one]*64]
for t in TYPES:
 shifts={(sx*i,sy*j)for i,j in {t,t[::-1]}for sx in (-1,1)for sy in (-1,1)}
 spec.append([neg(sump(cos[(x*i+y*j)%8]for i,j in shifts))for x,y in product(range(8),repeat=2)])


def local(w,row):
 assert w['V']==row['V'] and w['alpha']==w['q'] and w['Q']==24
 st=[sum(1<<i for i in e)for e in combinations(range(16),8)];loc={s:i for i,s in enumerate(st)}
 vb=zlib.decompress(base64.b64decode(row['trial']));assert len(vb)==4*comb(16,8)
 v=struct.unpack('<'+'i'*len(st),vb);norm=sum(x*x for x in v);assert norm
 # Direct Python-int bit expectation, no sparse/eigensolver/BLAS.
 def zprod(s,z):return (-1)**sum(not(s>>i&1)for i in z)
 def hop(e,z=()):
  i,j=e;assert i<j and not (set(e)&set(z));mask=(1<<j)-(1<<(i+1));total=0
  for c,s in enumerate(st):
   if ((s>>i)^(s>>j))&1:
    total-=(-1)**((s&mask).bit_count())*zprod(s,z)*v[c]*v[loc[s^((1<<i)|(1<<j))]]
  return total
 e=0
 for k,h,z,c in w['coeff']:
  if k=='Z':e+=c*sum(v[i]**2*zprod(s,z) for i,s in enumerate(st))
  else:
   assert k=='K';e+=c*hop(h,z)
 ray=F(e,4*w['q']*norm)
 assert ray==F(row['local_rayleigh'])
 g=[]
 for typ in TYPES:
  es=[e for e in combinations(range(16),2)if dtype(*e,4)==typ]
  mult=1 if typ[0]==0 else 2
  g.append(F(2*mult*sum(hop(e)for e in es),len(es)*norm))
 assert g==list(map(F,row['slopes']))
 p=[tuple(map(F,x))for x in row['p']]
 assert len(p)==64 and all(bounds(v)[0]>=0 and bounds(v)[1]<=1 for v in p)
 bvec=[pair(32)]+[pair(64*x)for x in g]
 assert [sump(mul(spec[i][j],p[j])for j in range(64))for i in range(5)]==bvec
 upper=F(2,w['Q'])*ray+F(w['V'],2);assert upper==F(row['overall_upper'])
 old=F(row['old'])
 assert old== (F(-91807,300000)if w['V']==2 else F(-849311,4800000))
 assert upper<old+F(1,1000)
 print('EXACT GLOBAL CAP',w['V'],upper,'gain upper',upper-old,'p range directed',min(bounds(v)[0]for v in p),max(bounds(v)[1]for v in p),flush=True)
if __name__=='__main__':
 rows=json.load(open(sys.argv[1]));assert len(rows)==2
 for name,row in zip(sys.argv[2:4],rows):local(json.load(open(name)),row)
