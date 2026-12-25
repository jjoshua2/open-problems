import json
from fractions import Fraction as F
from math import comb,isqrt
from itertools import combinations,product
from collections import defaultdict
# Literal Fourier interaction in ordered momentum-pair Fock basis.
xy=list(product(range(8),repeat=2))
C=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(n,a):return (n*a[0],n*a[1])
def sub(a,b):return add(a,mul(-1,b))
def shift(k,q,sign=1):return 8*((xy[k][0]+sign*q[0])%8)+(xy[k][1]+sign*q[1])%8
def v(q):return add(C[q[0]%8],C[q[1]%8])
def diff(a,c):return (xy[a][0]-xy[c][0],xy[a][1]-xy[c][1])
def act(w,i,create):
 assert bool((w>>i)&1)!=create
 return (w^(1<<i)),(-1)**((w&((1<<i)-1)).bit_count())
allpairs=list(combinations(range(64),2));totals=defaultdict(list)
def total(p):return tuple((xy[p[0]][k]+xy[p[1]][k])%8 for k in range(2))
for p in allpairs:totals[total(p)].append(p)
checked=0
for c,d in allpairs:
 w=(1<<c)|(1<<d);out=defaultdict(lambda:(0,0))
 for a,b in [(c,d),(d,c)]:
  w1,s1=act(w,a,False);w0,s2=act(w1,b,False);assert w0==0
  for q in xy:
   i,j=shift(a,q),shift(b,q,-1)
   if i==j:continue
   w2,s3=act(w0,j,True);w3,s4=act(w2,i,True)
   out[w3]=add(out[w3],mul(s1*s2*s3*s4,v(q)))
 for a,b in totals[total((c,d))]:
  t=(1<<a)|(1<<b)
  if t not in out:out[t]=(0,0)
  # Fourier normal-ordered operator has 1/(2N), expected direct-exchange 1/N.
  assert out[t]==mul(2,sub(v(diff(a,c)),v(diff(a,d)))),(a,b,c,d)
  checked+=1
 assert set(out)=={(1<<a)|(1<<b) for a,b in totals[total((c,d))]}
print('literal complete momentum 2-particle normalized CAR interaction checks',checked)
# Literal 8x8 bonds/seam and free kinetic exact shell count.
edges={tuple(sorted((k,shift(k,q)))) for k in range(64) for q in [(1,0),(0,1)]}
assert len(edges)==128 and sum(1 for a,b in edges if abs(xy[a][0]-xy[b][0])==7 or abs(xy[a][1]-xy[b][1])==7)==16
assert all(sum(i in e for e in edges)==4 for i in range(64))
# k0= sum of 25 negative eps (and 7 zero) /64.
S=10**30;sl=F(isqrt(2*S*S),S);sh=sl+F(1,S);es=[mul(-1,v(q)) for q in xy];negative=[e for e in es if e[0]+e[1]*sl<0 and e[0]+e[1]*sh<0];zero=[e for e in es if e==(0,0)]
assert len(negative)==25 and len(zero)==14 and (sum(e[0] for e in negative),sum(e[1] for e in negative))==(-28,-16)
# Exact bounded atanh series for entropy, no log floating premise.
def logupper(x):
 t=(x-1)/(x+1);m=40
 return 2*sum(t**(2*k+1)/F(2*k+1) for k in range(m))+2*t**(2*m+1)/((2*m+1)*(1-t*t))
D=comb(64,32);j=D.bit_length()-1
lnD=j*logupper(F(2))+logupper(F(D,2**j))
assert lnD/64<F(658,1000) and logupper(F(2))<F(7,10)
# Existing independently certified lower anchors, unchanged by pending quartic audit.
L={2:F(-2541499086547,4800000000000),4:F(-1603097,4800000)}
U={2:F(-145573223,500000000),4:F(-4003314469,25000000000)}
OLD={2:F(-2891613809,10000000000),4:F(-1597047107,10000000000)}
nom={2:F('-18.633949712984474')/64,4:F('-10.248601642408376')/64}
def m2(V,E):
 j=V//2; i=(E-L[V])/(V-j);c=1-2*i
 return max(F(1,64),F(1,64)+c/16,c/8,1-8*i)
def neg(E):return max(0,-E/4)
out=[]
for V in (2,4):
 v=U[V];assert OLD[V]>v>nom[V]
 row={'V':V,'U':str(v),'storage_total':str(v*64),'prior_U':str(OLD[V]),'gain':str(OLD[V]-v),'nominal_DMRG_gap':str(v-nom[V]),
      'ground_M2':str(m2(V,v)),'ground_neg':str(neg(v))}
 row['GC_M2']={str(T):str(m2(V,v+F(7,10)*T)) for T in [F(1,10),F(1,5),F(3,10),F(1,2)]}
 row['canonical_neg']={str(T):str(neg(v+F(658,1000)*T)) for T in [F(9,100),F(1,10),F(2,5),F(6,25)]}
 if V==4:
  row['canonical_wall_M2_and_prob']={str(T):str(1-4*(v+F(658,1000)*T-L[4])) for T in [F(0),F(1,10),F(11,100)]}
 assert m2(V,v)>m2(V,OLD[V]) and neg(v)>neg(OLD[V])
 out.append(row)
 print('V',V,row)
print('RESULT',json.dumps(out))
