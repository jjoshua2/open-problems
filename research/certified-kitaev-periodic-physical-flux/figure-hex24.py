import numpy as np
from itertools import product
def geometry(L,M,kind):
 if kind=='hex':
  n=12;key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12)
 else:
  n=L*M;key=lambda x,y:(x%L,y%M)
 reps={key(x,y):(x,y)for x,y in product(range(n),repeat=2)}
 assert len(reps)==n
 X=sorted(reps);ix={s:i for i,s in enumerate(X)}
 bonds=[]
 for i,k in enumerate(X):
  x,y=reps[k]
  for col,(dx,dy) in enumerate(((1,0),(0,1),(0,0))):
   j=ix[key(x-dx,y-dy)]
   bonds.append((i,j,col))
 assert len(set((i,j)for i,j,c in bonds))==3*n
 # tree gauge fix spanning connected 2n graph
 parent=list(range(2*n))
 def root(i):
  while i!=parent[i]:i=parent[i]
  return i
 tree=[];extra=[]
 for i,j,c in bonds:
  a,b=root(i),root(n+j)
  if a!=b:parent[a]=b;tree.append((i,j,c))
  else:extra.append((i,j,c))
 assert len(tree)==2*n-1 and len(extra)==n+1
 # plaquette cycle: A(x,y)->B(x-1,y)->A(x-1,y+1)->B(x-1,y+1)->A(x,y+1)->B(x,y)-> A(x,y)
 pla=[]
 # use 6-step distinct cycles from graph; short winding loops in 3x4 need explicit hex coordinates.
 for k in X:
  x,y=reps[k]
  a=[ix[key(x,y)],ix[key(x-1,y+1)],ix[key(x,y+1)]]
  b=[ix[key(x-1,y)],ix[key(x-1,y+1)],ix[key(x,y)]]
  edges=[(a[t],b[t])for t in range(3)]+[(a[(t+1)%3],b[t])for t in range(3)]
  # actual chosen displacement: A(x-1,y+1) -> B(x-1,y) yes.
  assert len(set(a))==len(set(b))==3 and all((i,j)in set((u,v)for u,v,c in bonds)for i,j in edges)
  pla.append(edges)
 # local D ordering, gauge pair orientation A then B, c final pairs A_i B_i.
 order=[4*i+c for i,j,c in bonds for _ in (0,)] # build actual permutation separately
 order=[k for i,j,c in bonds for k in (4*i+c,4*(n+j)+c)]+[k for i in range(n) for k in (4*i+3,4*(n+i)+3)]
 assert sorted(order)==list(range(8*n))
 sign=(-1)**sum(a>b for t,a in enumerate(order)for b in order[t+1:])
 return n,bonds,tree,extra,pla,sign
n,E,*_=geometry(2,2,'hex')
figure={
0:[(17,10),(19,8),(9,1),(11,12),(13,14),(7,6),(0,5),(2,3),(15,16),(4,18),(21,20),(23,22)],
1:[(22,11),(10,9),(8,7),(1,0),(12,2),(13,20),(14,15),(3,4),(6,23),(5,21),(16,17),(18,19)],
2:[(10,11),(8,9),(1,2),(12,13),(7,14),(6,0),(3,15),(16,23),(5,4),(22,21),(18,17),(20,19)]}
G={};H={}
for c,edges in figure.items():
 for i,j in edges:
  assert (i,c)not in G and (j,c)not in G;G[i,c]=j;G[j,c]=i
for i,j,c in E:
 H[i,c]=n+j;H[n+j,c]=i
for start in range(2*n):
 M={0:start};todo=[0];ok=True
 while todo and ok:
  i=todo.pop()
  for c in range(3):
   j=G[i,c];k=H[M[i],c]
   if j in M:
    if M[j]!=k:ok=False;break
   else:M[j]=k;todo.append(j)
 if ok and len(set(M.values()))==2*n:
  print("exact Fig.1(a) colored isomorphism",sorted(M.items()));break
else:raise AssertionError("no colored isomorphism")
