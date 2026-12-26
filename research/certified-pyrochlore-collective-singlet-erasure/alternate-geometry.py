from itertools import product,combinations,permutations
from collections import Counter
Ds=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
# independent conventional cubic periodic cells, FCC A sites even and coordinate sum=0 mod4.
for l in (2,3,4,5):
 P=4*l;M=2*P
 A=[x for x in product(range(0,P,2),repeat=3)if sum(x)%4==0]
 B={tuple((x+1)%P for x in a)for a in A}
 assert len(A)==len(B)==4*l**3
 label={};ends=default=None
 tets={}
 for a in A:
  for d in Ds:
   b=tuple((x+y)%P for x,y in zip(a,d));assert b in B
   m=tuple((2*x+y)%M for x,y in zip(a,d));assert m not in label
   label[m]=(a,b)
   tets.setdefault(('A',a),set()).add(m);tets.setdefault(('B',b),set()).add(m)
 n=len(label);assert n==16*l**3 and set(map(len,tets.values()))=={4}
 # all literal doubled physical nearest offsets squared8, no hidden cell label
 offsets={p for p in product(range(-2,3),repeat=3)if sum(x*x for x in p)==8}
 assert len(offsets)==12
 bond=set()
 for x in label:
  ne=[]
  for d in offsets:
   y=tuple((a+b)%M for a,b in zip(x,d))
   if y in label:
    ne.append(y);bond.add(tuple(sorted((x,y))))
  assert len(ne)==6
 from_tet=Counter(tuple(sorted(e))for p in tets.values()for e in combinations(p,2))
 assert set(from_tet)==bond and set(from_tet.values())=={1} and len(bond)==3*n
 for side,other in [('A','B'),('B','A')]:
  centers=[p for (k,a),p in tets.items()if k==side];lookup={x:p for (k,a),p in tets.items()if k==other for x in p};ct=Counter();K=Counter()
  for p in centers:
   groups={frozenset(lookup[x])for x in p};assert len(groups)==4 and len(set.union(*(set(q)for q in groups)))==16
   assert all(len(set(p)&q)==1 for q in groups)
   ct.update(groups);K.update(tuple(sorted(e))for q in [p]for e in combinations(q,2));K.update(tuple(sorted(e))for q in groups for e in combinations(q,2))
  assert set(ct.values())=={4}
  # H center +1/4 neighbors, orientations combined physical cover once; each orientation weight local gives all bonds 1
  # exact orientation per bond: 1 on center bonds, 4 on other after sum, then divide by4.
  for edge in bond:
   assert K[edge] in (1,4)
 print('conventional cubic',l,'n',n,'literal bonds',len(bond),'cover PASS')
