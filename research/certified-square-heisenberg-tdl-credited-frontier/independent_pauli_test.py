import itertools as it
from fractions import Fraction as F
import numpy as np
from collections import Counter
# direct 2x2 matrices (Gaussian integer entries represented exactly by Python complex,
# all intermediates small integer, so binary64 exact).
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]).astype(complex);P=[I,X,Y,Z]
M={}
for a,b in it.product(range(4),repeat=2):
 q=P[a]@P[b];hits=[(c,e)for c in range(4)for e in [1,-1,1j,-1j]if np.array_equal(q,e*P[c])];assert len(hits)==1;M[a,b]=hits[0]
 for c,e in hits:
  if a and b:
   ph,l=_mul1(a,b);assert (l,(1j)**ph)==(c,e)
# independent definition semantics of all local operator types (before i-phase).
POL={0:[((3,),1)],1:[((),1)],2:[((1,2),1),((2,1),-1)],3:[((1,1),1),((2,2),1),((3,3),1)],4:[((1,2),1),((2,1),1)],5:[((1,2,3),1),((1,3,2),-1),((2,1,3),-1),((2,3,1),1),((3,1,2),1),((3,2,1),-1)],6:[((3,1,1),1),((3,2,2),1),((3,3,3),1)]}
def mats(s):
 if not s:yield [];return
 a=s[0]
 for j in range(1,len(s)):
  for r in mats(s[1:j]+s[j+1:]):yield [(a,s[j])]+r
dimers=list(mats(list(range(6))))
def ev(word,D):
 ans=1
 for a,b in D:
  x=word[a];y=word[b]
  if x==0 and y==0:continue
  if x!=y:return 0
  ans=-ans
 return ans
ncase=0
for typ in [[0,2,6],[1,3,5],[4]]:
 for k,l in it.product(typ,repeat=2):
  u=len(POL[k][0][0]);v=len(POL[l][0][0])
  for joints in it.product(range(u+1),repeat=v):
   active=[x for x in joints if x]
   if len(set(active))<len(active):continue
   code=sum(x<<(2*j)for j,x in enumerate(joints))
   right=[x-1 if x else u+j for j,x in enumerate(joints)]
   # 6 sites contain all indices because both operator word lengths <=3.
   tab=product_table(k,l,code)
   for D0 in dimers:
    full=0j
    for a,ca in POL[k]:
     for b,cb in POL[l]:
      word=[0]*6
      for i,p in enumerate(a):word[i]=p
      phase=(1j)**(v%2-u%2)
      for j,p in zip(right,b):
       c,e=M[word[j],p];word[j]=c;phase*=e
      full+=ca*cb*phase*ev(word,D0)
    pred=0
    for keep,val in tab:
     word=[0]*6
     for i,x in enumerate(keep):word[x]=i//2+1
     pred+=val*ev(word,D0)
    assert full.real==pred and full.imag==0,(k,l,joints,D0,full,pred)
    ncase+=1
print("INDEPENDENT PAULI DIMER EXACT",ncase,"product_table expectation cases; 16 Gaussian-integer Pauli multiplications")
# For arbitrarily large compatible multiples 24, test finite exact lattice quotient involutions:
# standard square nearest neighbors once; reflection across cut x=10.5 has two seams; both
# are between sublattices, no edges within half-space across cut beyond matching reflection.
for L in [24,48,96]:
 N=L*L;edges={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L))))for x,y in it.product(range(L),repeat=2)for dx,dy in [(1,0),(0,1)]}
 assert len(edges)==2*N
 theta=lambda s:((21-s[0])%L,s[1])
 assert {tuple(sorted(map(theta,e)))for e in edges}==edges
 leftx={(10-j)%L for j in range(L//2)};cut=[(a,b)for a,b in edges if (a[0] in leftx)!=(b[0] in leftx)]
 assert len(cut)==2*L and all(theta(a)==b for a,b in cut)
 for q0,q1,n in [(1,0,24),(1,1,24),(1,1,12),(5,1,24),(5,5,24)]:
  h=Counter((q0*x+q1*y)%n for x,y in it.product(range(L),repeat=2));assert set(h.values())=={N//n}
print("INDEPENDENT REFLECTION/FERMAT TORUS GEOMETRY", [24,48,96])
