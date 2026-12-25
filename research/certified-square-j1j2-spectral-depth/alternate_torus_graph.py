from itertools import combinations,product,permutations
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
import json
# Directly enumerate actual torus subsets containing origin; quotient by translating each vertex to origin.
def xy(k):return (k%8,k//8)
def code(x,y):return x%8+8*(y%8)
def step(p,d):
 x,y=xy(p);return code(x+d[0],y+d[1])
D=[(x,y)for x,y in product([-1,0,1],repeat=2) if x or y]
A={(p,step(p,d)):1+(abs(d[0])+abs(d[1])==2) for p in range(64)for d in D}
assert Counter(A.values())=={1:256,2:256}
S={frozenset([0])}
for n in range(2,7):
 S={s|{step(p,d)} for s in S for p in s for d in D if step(p,d) not in s}
 def norm(s):
  return min(tuple(sorted(step(p,tuple(-z for z in xy(q)))for p in s))for q in s)
 SS=set(map(norm,S));E=list(combinations(range(n),2));classes=set()
 for s in SS:
  M=[[A.get((p,q),0)for q in s]for p in s]
  # compare independent lex weight invariant sorting (two-shell row histogram)
  parts={}
  for i,row in enumerate(M):parts.setdefault((sum(v==1 for v in row),sum(v==2 for v in row)),[]).append(i)
  classes.add(min(tuple(M[p[i]][p[j]] for i,j in E)for P in product(*(permutations(parts[k])for k in sorted(parts)))for p in [sum(P,())]))
 for J in ['2_5','1_2','3_5']:
  assert classes=={tuple(r['p'])for r in json.load(open(f'prod{n}_{J}.json'))}
 print('actual torus rooted subsets',n,len(S),'translation',len(SS),'weighted classes',len(classes),flush=True)
print('PASS all252 literal actual torus classes')
