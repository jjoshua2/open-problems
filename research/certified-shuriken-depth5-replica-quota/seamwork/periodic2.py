import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
# exact local seed helpers, no pair contraction launch
exec(Path('seam.py').read_text().split('start=time.time();rows=')[0])
import scipy.linalg as sla
from collections import defaultdict
from itertools import combinations,product
# real Pauli algebra canonical products; matrices exact integer
single=[np.array([[0,1],[1,0]],int),np.array([[0,-1],[1,0]],int),np.array([[-1,0],[0,1]],int)]
ident=np.eye(2,dtype=int)
table={}
for a,b in product(range(3),repeat=2):
 M=single[a]@single[b]
 for c,Q in [(-1,ident)]+list(enumerate(single)):
  for sign in [1,-1]:
   if np.array_equal(M,sign*Q):table[a,b]=(sign,c)
assert len(table)==9
def mulword(a,b):
 d=dict(a);sgn=1
 for i,z in b:
  if i in d:
   s,c=table[d[i],z];sgn*=s
   if c<0:del d[i]
   else:d[i]=c
  else:d[i]=z
 return sgn,tuple(sorted(d.items()))
def poly_mul(A,B):
 C=defaultdict(int)
 for a,x in A.items():
  for b,y in B.items():
   sign=x*y;w=[]
   for p,q in zip(a,b):
    s,t=mulword(p,q);sign*=s;w.append(t)
   C[tuple(w)]+=sign
 return {w:z for w,z in C.items()if z}
def poly_add(A,B):
 C=defaultdict(int,A)
 for w,z in B.items():C[w]+=z
 return {w:z for w,z in C.items()if z}
tiles=[[(x+8*i,y+4*j)for x,y in S]for j in range(2)for i in range(2)]
graph={}
for a,b in combinations(range(4),2):
 E=[(i,j)for i,P in enumerate(tiles[a])for j,Q in enumerate(tiles[b])if any(adj(P,(Q[0]+dx,Q[1]))for dx in [-16,0,16])]
 if E:graph[a,b]=E
resp=[(0,1),(2,3),(0,2),(1,3)];assert set(graph)==set(resp)
def seam(e):
 a,b=e;P=defaultdict(int)
 for i,j in graph[e]:
  for z in range(3):
   w=[()]*4;w[a]=((i,z),);w[b]=((j,z),);P[tuple(w)]+= -1 if z==1 else 1
 return dict(P)
V=[seam(e)for e in resp]
B=[{((),(),(),()):1}]+V
labels=['P']+['V'+str(i)for i in range(4)]
for i in range(4):
 B.append(poly_mul(V[i],V[i]));labels.append(f'V{i}²')
for i,j in combinations(range(4),2):
 P=poly_mul(V[i],V[j]);Q=poly_mul(V[j],V[i])
 if P==Q:C=P
 else:C=poly_add(P,Q)
 B.append(C);labels.append(f'V{i}V{j}sym')
# all local words (distinct-site Pauli maps) from all four tile factors
words=sorted({w for P in B for t in P for w in t});lookup={w:i for i,w in enumerate(words)}
print('basis',list(zip(labels,map(len,B))),'local words',len(words),flush=True)
def applyword(w):
 v=p
 for i,z in reversed(w):v=op(v,i,z)
 return v
A=np.array([applyword(w)for w in words],dtype=np.int64)
G=dot(A,A);H=dot(A,hv(A))
P={(i,z):dot(A,op(A,i,z))for i in sorted({i for e in graph.values()for pair in e for i in pair})for z in range(3)}
assert np.array_equal(G,G.T)and np.array_equal(H,H.T)
for (i,z),M in P.items():assert np.array_equal(M,M.T if z!=1 else -M.T)
def encoded(B0):
 terms=list(B0);return np.array([[lookup[w]for w in t]for t in terms],dtype=np.int32).T,np.array([B0[t]for t in terms],dtype=np.int64)
I=[encoded(X)for X in B]
# Numerical screen only; same exact local matrix elements. Full H raw normalized to n^4.
Gf=G.astype(float)/norm;Hf=H.astype(float)/norm;Pf={k:v.astype(float)/norm for k,v in P.items()}
def contraction(a,b,GG,HH,PP):
 ia,ca=I[a];ib,cb=I[b]
 gs=[GG[ia[k,:,None],ib[k,None,:]]for k in range(4)]
 cc=ca[:,None]*cb[None,:]
 totalG=cc*gs[0]*gs[1]*gs[2]*gs[3]
 totalH=0
 for k in range(4):
  v=cc*HH[ia[k,:,None],ib[k,None,:]]
  for l in range(4):
   if k!=l:v=v*gs[l]
  totalH=totalH+v
 for (k,l),E in graph.items():
  for i,j in E:
   for z in range(3):
    v=cc*(-1 if z==1 else 1)*PP[i,z][ia[k,:,None],ib[k,None,:]]*PP[j,z][ia[l,:,None],ib[l,None,:]]
    for t in range(4):
     if t not in [k,l]:v=v*gs[t]
    totalH=totalH+v
 return totalG.sum(),totalH.sum()

dim=len(B);w=[1000000, -127321, -129935, -116681, -116681, 9695, 14663, 9166, 9166, 18064, 8442, 8442, 17148, 17148, 14405];assert dim==len(w)
Go=G.astype(object);Ho=H.astype(object);Po={k:v.astype(object)for k,v in P.items()}
GE=[[0]*dim for _ in range(dim)];HE=[[0]*dim for _ in range(dim)]
for i in range(dim):
 for j in range(i+1):
  g,h=contraction(i,j,Go,Ho,Po);GE[i][j]=GE[j][i]=int(g);HE[i][j]=HE[j][i]=int(h)
 print('exact row',i,flush=True)
n=sum(w[i]*w[j]*GE[i][j]for i,j in product(range(dim),repeat=2));h=sum(w[i]*w[j]*HE[i][j]for i,j in product(range(dim),repeat=2));assert n>0
e=F(h,4*48*n);assert e<F(-8439,20000)
print('exact upper',float(e),w,flush=True)
Path('periodic2_rows.json').write_text(json.dumps(dict(labels=labels,coeff=w,G=GE,H=HE,norm=n,raw=h,site=str(e),term_counts=list(map(len,B))),indent=2)+'\n')
