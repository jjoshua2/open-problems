import json,struct,zlib,base64,hashlib,sys
from collections import defaultdict
from itertools import product,combinations
from pathlib import Path
from fractions import Fraction as F
import numpy as np
# Independent Pauli polynomial algebra: signed bit permutation, not table multiplication.
def scalar(mask):return -1 if mask.bit_count()%2 else 1
def mulword(a,b):return (scalar(a[1]&b[0]),(a[0]^b[0],a[1]^b[1]))
def mul(A,B):
 C=defaultdict(int)
 for a,x in A.items():
  for b,y in B.items():
   s=x*y;v=[]
   for p,q in zip(a,b):
    z,r=mulword(p,q);s*=z;v.append(r)
   C[tuple(v)]+=s
 return {w:c for w,c in C.items()if c}
def add(A,B):
 C=defaultdict(int,A)
 for w,c in B.items():C[w]+=c
 return {w:c for w,c in C.items()if c}
def wop(i,k):
 m=1<<(11-i)
 # original convention: X, J=[[0,-1],[1,0]], Z=[[-1,0],[0,1]]
 return (-1 if k==2 else 1,(m if k<2 else 0,m if k>0 else 0))
D=json.load(open('trial12.json'));S=list(map(tuple,D['S']));raw=zlib.decompress(base64.b64decode(D['half']));assert hashlib.sha256(raw).hexdigest()==D['decoded_half_sha256']
half=list(struct.unpack('<'+str(len(raw)//2)+'h',raw));W=sorted(sum(1<<i for i in a)for a in combinations(range(12),6));p=np.zeros(4096,np.int64)
for w,a in zip(W,half+[D['sgn']*x for x in half[::-1]]):p[int(format(w,'012b')[::-1],2)]=a
bits=np.arange(4096,dtype=np.int64)
def edge(P,Q):
 x,y=P;a,b=Q;dx,dy=x-a,y-b
 return dx*dx+dy*dy==2 or (dx*dx+dy*dy==4 and x%2 and y%2 and a%2 and b%2 and (x+1)//4==(a+1)//4 and (y+1)//4==(b+1)//4)
E=[(i,j)for i,j in combinations(range(12),2)if edge(S[i],S[j])]
assert len(E)==18
sign=np.array([scalar(i)for i in range(4096)],dtype=np.int64)
def op(v,w):
 f,z=w;return v[...,bits^f]*sign[(bits^f)&z]
def h(v):
 out=np.zeros_like(v)
 for i,j in E:
  mi=1<<(11-i);mj=1<<(11-j);f=((bits&mi)!=0)!=((bits&mj)!=0)
  out+=(1-2*f)*v+2*f*v[...,bits^(f*(mi|mj))]
 return out
norm=int(p@p);assert norm==23249668320 and int(p@h(p))==-463135403728
# exact direct local integer matrix product; intermediate absolute products <= row Cauchy bound.
def dot(A,B):
 mx=max(sum(int(x)**2 for x in row)for row in A)
 my=max(sum(int(x)**2 for x in row)for row in B)
 assert mx*my<2**126
 return A@B.T
def solve(width,periodic,name):
 K=2*width;tiles=[[(x+8*i,y+4*j)for x,y in S]for j in range(2)for i in range(width)]
 graph={}
 for a,b in combinations(range(K),2):
  es=[(i,j)for i,P in enumerate(tiles[a])for j,Q in enumerate(tiles[b])if any(edge(P,(Q[0]+d,Q[1]))for d in ([-8*width,0,8*width]if periodic else [0]))]
  if es:graph[a,b]=es
 resp=[(0,1),(2,3),(0,2),(1,3)]if width==2 else sorted(graph)
 assert set(resp)==set(graph)
 def seam(e):
  a,b=e;C=defaultdict(int)
  for i,j in graph[e]:
   for k in range(3):
    s,u=wop(i,k);t,v=wop(j,k);w=[(0,0)]*K;w[a]=u;w[b]=v;C[tuple(w)]+=s*t*(-1 if k==1 else 1)
  return dict(C)
 V=[seam(e)for e in resp]
 B=[{tuple([(0,0)]*K):1}]+V
 labels=['P']+['V'+str(i)for i in range(len(V))]
 for i,x in enumerate(V):B.append(mul(x,x));labels.append(f'V{i}²')
 for i,j in combinations(range(len(V)),2):
  u,v=mul(V[i],V[j]),mul(V[j],V[i]);B.append(u if u==v else add(u,v));labels.append(f'V{i}V{j}sym')
 R=json.load(open(name))
 if width==3:
  idx=R['indices'];B=[B[i]for i in idx];labels=[labels[i]for i in idx]
 assert labels==R['labels'] and list(map(len,B))==R['term_counts']
 words=sorted({w for c in B for t in c for w in t});lookup={w:i for i,w in enumerate(words)}
 A=np.array([op(p,w)for w in words],dtype=np.int64)
 # compare local action with direct bit invol involution; each vector exactly norm.
 assert all(int(a@a)==norm for a in A)
 G=dot(A,A).astype(object);H=dot(A,h(A)).astype(object)
 P={(i,k):(s*dot(A,op(A,w)).astype(object))for i in sorted({i for es in graph.values()for e in es for i in e})for k in range(3)for s,w in [wop(i,k)]}
 pts=[]
 for b in B:
  tt=list(b);pts.append((np.array([[lookup[w]for w in t]for t in tt],dtype=np.int32).T,np.array([b[t]for t in tt],dtype=object)))
 # complete tensor network without assumed zero entry; compare every matrix entry.
 for i,(a,x)in enumerate(pts):
  for j,(b,y)in enumerate(pts[:i+1]):
   M=[G[a[k,:,None],b[k,None,:]]for k in range(K)]
   c=x[:,None]*y[None,:]
   def combine(changes={}):
    z=c
    for k,m in enumerate(M):z=z*changes.get(k,m)
    return z
   gg=combine().sum()
   hh=sum(combine({k:H[a[k,:,None],b[k,None,:]]}).sum()for k in range(K))
   for (k,l),es in graph.items():
    for s,t in es:
     for z in range(3):
      hh+=(-1 if z==1 else 1)*combine({k:P[s,z][a[k,:,None],b[k,None,:]],l:P[t,z][a[l,:,None],b[l,None,:]]}).sum()
   assert int(gg)==R['G'][i][j] and int(hh)==R['H'][i][j],(name,i,j)
  print(name,'independent row',i,flush=True)
 w=R['coeff'];nn=sum(w[i]*w[j]*R['G'][i][j]for i,j in product(range(len(w)),repeat=2));hh=sum(w[i]*w[j]*R['H'][i][j]for i,j in product(range(len(w)),repeat=2))
 assert nn==R['norm']>0 and hh==R['raw'] and F(hh,4*K*12*nn)==F(R['site'])
 print(name,'PASS all independent matrices and normalized Rayleigh',flush=True)
for width,periodic,name in [(2,False,'general2_rows.json'),(2,True,'periodic2_rows.json'),(3,True,'periodic72_rows.json')]:
 if len(sys.argv)==1 or name in sys.argv:solve(width,periodic,name)
