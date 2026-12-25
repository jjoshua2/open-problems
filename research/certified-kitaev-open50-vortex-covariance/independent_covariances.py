import json,sys
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
r=json.loads(sys.argv[1]);L=list(map(int,r["mass_low"]));U=list(map(int,r["mass_high"]));assert len(L)==len(U)==137 and 0<L[0]<=U[0] and all(0<=a<=b for a,b in zip(L,U))
X=list(product(range(1,5),range(4)));pairs=list(combinations(range(16),2))
def enc(a,b):
 D=10**14; return [str(F((a*D).numerator//(a*D).denominator,D)),str(F(-((-b*D).numerator//(-b*D).denominator),D))]
p=[(F(l,U[0]),F(u,L[0]))for l,u in zip(L[1:],U[1:])]
assert [enc(*v) for v in p[:16]]==r["marginals"]
C=[]
for k,(i,j) in enumerate(pairs):
 pi,pj,pij=p[i],p[j],p[16+k];a=pij[0]-pi[1]*pj[1];b=pij[1]-pi[0]*pj[0];C.append((a,b))
 x,y=X[i];z,w=X[j];dx=z-x;dy=w-y;adj=(dx,dy) in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]
 old=r["pairs"][k];assert [old["i"],old["j"]]==[i,j] and old["adjacent"]==adj and old["p"]==enc(*pij) and old["cov"]==enc(a,b)
def bounds_avg(v):return (sum(x[0]for x in v)/len(v),sum(x[1]for x in v)/len(v))
def ratio(a,b):
 assert min(b)>0
 return (a[0]/b[1],a[1]/b[0])
def distance(i,j):
 a,b=X[i];c,d=X[j];dx=c-a;dy=d-b
 return max(abs(dx),abs(dy),abs(dx+dy))
D=Counter(distance(*pair) for pair in pairs);assert list(D[k]for k in sorted(D))==[33,41,31,10,4,1]
adj=[C[k]for k,pair in enumerate(pairs)if distance(*pair)==1];non=[C[k]for k,pair in enumerate(pairs)if distance(*pair)>1]
assert len(adj)==33 and len(non)==87;ma=bounds_avg(adj);mn=bounds_avg(non)
assert ma[0]>mn[1]>0 and mn[0]>0
def signs(v):return [sum(a>0 for a,b in v),sum(b<0 for a,b in v),sum(a<=0<=b for a,b in v)]
bd=[i for i in range(16) if sum(distance(i,j)==1 for j in range(16) if i!=j)<6];it=[i for i in range(16)if i not in bd];assert it==[5,6,9,10]
rb=ratio(bounds_avg([p[i]for i in bd]),bounds_avg([p[i]for i in it]))
V=(2*sum(a for a,b in C),2*sum(b for a,b in C));assert V[0]>0
out=dict(T=r["T"],mean=enc(*bounds_avg(p[:16])),adj_signs=signs(adj),non_signs=signs(non),all_signs=signs(C),boundary_ratio=enc(*rb),excess_var=enc(*V),sign=[1 if a>0 else -1 if b<0 else 0 for a,b in C])
print(json.dumps(out,separators=(",",":")))
