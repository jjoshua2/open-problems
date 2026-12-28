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
def mul(a,b):
 p,w=a;q,v=b
 sign=sum(i>j for i in w for j in v)
 return ((p+q+2*sign)%4,tuple(sorted(set(w)^set(v))))
def word(seq,p=0):
 a=(p,())
 for i in seq:a=mul(a,(0,(i,)))
 return a
for L,M,kind in [(3,4,'rect'),(4,4,'rect'),(2,2,'hex')]:
 n,bonds,tree,extra,pla,sign=geometry(L,M,kind)
 ecolors={(i,j):c for i,j,c in bonds}
 for i,j,c in bonds:
  S=mul(word([4*i+c,4*i+3],1),word([4*(n+j)+c,4*(n+j)+3],1))
  UP=mul(word([4*i+c,4*(n+j)+c],1),word([4*i+3,4*(n+j)+3],1))
  assert S==((UP[0]+2)%4,UP[1])
 for edges in pla:
  active={}
  U=(0,());W=(0,());D=(0,())
  for i,j in edges:
   c=ecolors[i,j]
   active.setdefault(i,set()).add(c);active.setdefault(n+j,set()).add(c)
   U=mul(U,word([4*i+c,4*(n+j)+c],1))
  for i,used in sorted(active.items()):
   assert len(used)==2
   c=next(iter(set(range(3))-used))
   W=mul(W,word([4*i+c,4*i+3],1))
   D=mul(D,word(range(4*i,4*i+4)))
  assert mul(W,D)==U
 # explicit operator total projector relation
 gauge=(0,());matter=(0,())
 for i,j,c in bonds:gauge=mul(gauge,word([4*i+c,4*(n+j)+c],1))
 for i in range(n):matter=mul(matter,word([4*i+3,4*(n+i)+3],1))
 allD=word(range(8*n))
 GM=mul(gauge,matter)
 assert GM[1]==allD[1] and (-1)**((GM[0]-allD[0])//2)==sign
 print(kind,L,M,"all bond Majorana signs, every plaquette physical flux, and global D parity pass")
