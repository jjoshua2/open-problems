ROWS=[{"h":8,"fams":[[1,8]],"P":16,"minA":8,"maxA":8},{"h":8,"fams":[[2,4]],"P":128,"minA":10,"maxA":10},{"h":8,"fams":[[3,3]],"P":576,"minA":8,"maxA":10},{"h":8,"fams":[[2,5]],"P":5632,"minA":7,"maxA":10},{"h":8,"fams":[[1,8],[2,4],[3,3],[2,5]],"P":6224,"minA":7,"maxA":10},{"h":8,"fams":[[2,4,7]],"P":56960,"minA":7,"maxA":10},{"h":14,"fams":[[2,7]],"P":128,"minA":19,"maxA":19},{"h":14,"fams":[[2,8]],"P":1920,"minA":18,"maxA":19},{"h":14,"fams":[[3,5]],"P":1920,"minA":18,"maxA":20},{"h":14,"fams":[[4,4]],"P":7680,"minA":16,"maxA":20},{"h":14,"fams":[[2,8],[3,5],[4,4]],"P":11520,"minA":16,"maxA":20},{"h":14,"fams":[[2,7,13]],"P":87936,"minA":16,"maxA":19}]
from itertools import product,combinations
import json,time
N=64;edges=[(i,((i%8+1)%8)+8*(i//8))for i in range(64)]+[(i,(i%8)+8*((i//8+1)%8))for i in range(64)]
assert len({tuple(sorted(e))for e in edges})==128
neighbors=[[]for i in range(64)]
for i,j in edges:neighbors[i].append(j);neighbors[j].append(i)
assert all(len(x)==4 for x in neighbors)
ALL=(1<<64)-1
M=lambda s:sum(1<<i for i in s)
def windows(a,b):
 return {M(((i+dx)%8)+8*((j+dy)%8) for dx in range(w)for dy in range(z))for w,z in [(a,b),(b,a)]for i,j in product(range(8),repeat=2)}
def bits(m):
 while m:
  x=m&-m;yield x.bit_length()-1;m-=x
def masks(F,h):
 P=set()
 for fam in F:
  a,b=fam[:2];k=fam[2]if len(fam)>2 else h
  for w in windows(a,b):
   I=list(bits(w));O=list(bits(ALL^w))
   for j in range(k,min(h,len(I))+1):
    ext=[M(x)for x in combinations(O,h-j)]
    for x in combinations(I,j):
     v=M(x);P.update(v|e for e in ext)
 return P
results=[]
for r in ROWS:
 h=r["h"];P=masks(r["fams"],h);assert len(P)==r["P"]
 SA=SE=SC=SD=0;amin=1000;amax=0
 for m in P:
  A=0;degree=[0]*64;E=0
  for i,j in edges:
   a=(m>>i)&1;b=(m>>j)&1
   if a and b:A+=1
   elif not(a or b):degree[i]+=1;degree[j]+=1;E+=1
  assert E==128-4*h+A
  C=sum(d*(d-1)//2 for d in degree);D=E*(E-1)//2-C
  assert D>=0
  SA+=A;SE+=E;SC+=C;SD+=D;amin=min(amin,A);amax=max(amax,A)
 assert amin==r["minA"] and amax==r["maxA"]
 results.append(dict(h=h,fams=r["fams"],count=len(P),sumA=SA,sumE=SE,sumAdjacent=SC,sumDisjoint=SD))
 print(h,r["fams"],len(P),SA,SE,SC,SD,flush=True)
print("ROWS",json.dumps(results,separators=(',',':')))
