from fractions import Fraction as F
from itertools import product,permutations
import json,sys
R=json.load(sys.stdin)
# exact quotient enumeration all local connected graph types up to 4
def graphkey(S,L):
 S=sorted(S); E={(i,j) for i,u in enumerate(S) for j,v in enumerate(S) if i<j and ((u[0]-v[0])%L,(u[1]-v[1])%L) in ((1,0),(L-1,0),(0,1),(0,L-1))}
 return min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E)) for p in permutations(range(len(S))))
for L in [8,16,24]:
 S={frozenset([(0,0)])}; keys=[]
 for n in range(1,5):
  keys.append({graphkey(s,L) for s in S})
  S={s|{((x+dx)%L,(y+dy)%L)} for s in S for x,y in s for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)] if ((x+dx)%L,(y+dy)%L) not in s}
 assert list(map(len,keys))==[1,1,1,3]
 print('connected graph counts',L,list(map(len,keys)))
 for r in R:
  for n,E,*_ in r['class_floor']:
   canon=min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E)) for p in permutations(range(n)))
   assert canon in keys[n-1]
 # exact actual tile census
 edges=set()
 for x,y in product(range(L),repeat=2):
  for dx,dy in [(1,0),(0,1)]:
   edges.add(tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L)))))
 blocks=L//2*L//4
 assert len(edges)==2*L*L
 local={};seam={}
 for (x,y),(a,b) in edges:
  it=(x%2+2*(y%4)); jt=a%2+2*(b%4)
  E=local if (x//2,y//4)==(a//2,b//4) else seam
  k=tuple(sorted((it,jt)));E[k]=E.get(k,0)+1
 assert len(local)==10 and len(seam)==6 and set(local.values())=={blocks} and set(seam.values())=={blocks}
 print('tile',L,blocks,'internal',local,'seam',seam)
for r in R:
 h=F(r['h']);c=r['trial'];p=c['vector'];n=8;assert len(p)==256 and min(p)>0
 q=sum(v*v for v in p);zz=lambda b,i:1-2*((b>>i)&1)
 m=[sum(v*v*zz(b,i) for b,v in enumerate(p)) for i in range(n)]
 E=[(i,i+1) for i in range(n) if i%2==0]+[(i,i+2) for i in range(n-2)]
 s=[(1,0),(3,2),(5,4),(7,6),(6,0),(7,1)]
 I=-sum(v*v*zz(b,i)*zz(b,j) for b,v in enumerate(p) for i,j in E)
 X=sum(v*p[b^(1<<i)] for b,v in enumerate(p) for i in range(n));C=-sum(m[i]*m[j] for i,j in s)
 U=(F(I,q)-h*F(X,q)+F(C,q*q))/n
 assert (q,m,I,X,C)==(c['q'],c['Z'],c['internal'],c['X'],c['Es']) and U==F(c['U'])
 L=min(F(x[4]) for x in r['class_floor']);gap=L-U
 assert L==F(r['L']) and gap==F(r['gap'])
 T=F(8,1000) if h==F(61,20) else F(1,100)
 # exp(.7)>2 by positive Taylor truncated degree 3
 assert sum(F(7,10)**k/F([1,1,2,6][k]) for k in range(4))>2
 assert gap>F(7,10)*T
 print('strict',h,'gap',float(gap),'T',T,'remaining',float(gap-F(7,10)*T))
