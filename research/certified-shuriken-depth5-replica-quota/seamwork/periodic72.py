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
K=6;tiles=[[(x+8*i,y+4*j)for x,y in S]for j in range(2)for i in range(3)]
graph={}
for a,b in combinations(range(K),2):
 E=[(i,j)for i,P in enumerate(tiles[a])for j,Q in enumerate(tiles[b])if any(adj(P,(Q[0]+dx,Q[1]))for dx in [-24,0,24])]
 if E:graph[a,b]=E
resp=sorted(graph);assert len(resp)==9
def seam(e):
 a,b=e;P=defaultdict(int)
 for i,j in graph[e]:
  for z in range(3):
   w=[()]*K;w[a]=((i,z),);w[b]=((j,z),);P[tuple(w)]+= -1 if z==1 else 1
 return dict(P)
V=[seam(e)for e in resp]
B=[{tuple([()]*K):1}]+V
labels=['P']+['V'+str(i)for i in range(len(V))]
for i in range(len(V)):
 B.append(poly_mul(V[i],V[i]));labels.append(f'V{i}²')
for i,j in combinations(range(len(V)),2):
 P=poly_mul(V[i],V[j]);Q=poly_mul(V[j],V[i])
 if P==Q:C=P
 else:C=poly_add(P,Q)
 B.append(C);labels.append(f'V{i}V{j}sym')
selection=json.load(open('periodic72_selected.json'));indices=selection['indices'];w=selection['coeff'];assert len(indices)==len(set(indices))==len(w)
B=[B[i]for i in indices];labels=[labels[i]for i in indices];assert labels==selection['labels']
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
 gs=[GG[ia[k,:,None],ib[k,None,:]]for k in range(K)]
 cc=ca[:,None]*cb[None,:]
 totalG=cc
 for z in gs:totalG=totalG*z
 totalH=0
 for k in range(K):
  v=cc*HH[ia[k,:,None],ib[k,None,:]]
  for l in range(K):
   if k!=l:v=v*gs[l]
  totalH=totalH+v
 for (k,l),E in graph.items():
  for i,j in E:
   for z in range(3):
    v=cc*(-1 if z==1 else 1)*PP[i,z][ia[k,:,None],ib[k,None,:]]*PP[j,z][ia[l,:,None],ib[l,None,:]]
    for t in range(K):
     if t not in [k,l]:v=v*gs[t]
    totalH=totalH+v
 return totalG.sum(),totalH.sum()

dim=len(B);Go=G.astype(object);Ho=H.astype(object);Po={k:v.astype(object)for k,v in P.items()}
GE=[[0]*dim for _ in range(dim)];HE=[[0]*dim for _ in range(dim)]
for i in range(dim):
 for j in range(i+1):
  g,h=contraction(i,j,Go,Ho,Po);GE[i][j]=GE[j][i]=int(g);HE[i][j]=HE[j][i]=int(h)
 print('exact row',i,flush=True)
n=sum(w[i]*w[j]*GE[i][j]for i,j in product(range(dim),repeat=2));h=sum(w[i]*w[j]*HE[i][j]for i,j in product(range(dim),repeat=2));assert n>0
e=F(h,4*72*n);assert e<F(-8439,20000)
print('exact upper',float(e),w,flush=True)
Path('periodic72_rows.json').write_text(json.dumps(dict(labels=labels,indices=indices,coeff=w,G=GE,H=HE,norm=n,raw=h,site=str(e),term_counts=list(map(len,B))),indent=2)+'\n')
