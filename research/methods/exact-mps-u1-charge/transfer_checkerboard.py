"""Exact integer MPS norm/H via FLINT; arbitrary local nonorthogonal metric."""
import json,sys,time,gzip,base64,hashlib
from pathlib import Path
from fractions import Fraction as Q
from math import ceil
import numpy as np
from flint import fmpz_mat
import argparse
from time import perf_counter
parser=argparse.ArgumentParser()
parser.add_argument('candidate')
parser.add_argument('witness')
parser.add_argument('--cache')
parser.add_argument('--reference',required=True)
args=parser.parse_args()
sys.path.insert(0,str(Path(args.candidate).resolve()))
from local_exactD import geometry,projections,d
from exact_transfer import charge_sparse
assert d==3
F=lambda X:fmpz_mat(X.shape[0],X.shape[1],[int(x)for x in X.flat])
w=json.loads((Path(args.candidate)/args.witness).read_text());nx,ny=w['nx'],w['ny'];coords=list(map(tuple,w['coords']));N=nx*ny
assert len(coords)==N and set(coords)=={(x,y)for x in range(nx)for y in range(ny)}
# derive geometry from independent full ring graph, not just source screen links.
links={(2,0):[(6+i+j,i+k)for i in (0,2,4)for j in (0,1)for k in (0,1)],(0,1):[(i,j)for i in (5,11)for j in (0,6)]}
es0=[]
for x in range(nx):
 for y in range(ny):
  a=x*ny+y
  for dx,dy in [(2,0),(0,1)]:
   X,Y=x+dx//2,y+dy
   if X<nx and Y<ny:es0.extend((a,X*ny+Y,i,j)for i,j in links[dx,dy])
es,_=geometry({'nx':nx,'ny':ny,'seams':es0})
keys=list(map(tuple,w['keys']));dloc=len(keys)
if args.cache:
 z=json.loads(Path(args.cache).read_text());assert list(map(tuple,z['keys']))==keys
 G=np.array(z['G'],dtype=object);H=np.array(z['H'],dtype=object);P={(i,t):np.array(M,dtype=object)for i,t,M in z['P']};pp=z['pp']
else:G,H,P,pp=projections(keys,es)
# Check full MPS fixed total magnetic number at exact integer level, including zero boundaries.
qs=w['q'];assert qs[0]==[0] and qs[-1]==[0] and len(qs)==N+1
sh={'I':0,'Z':0,'P':1,'M':-1,**{'D'+str(j):0 for j in range(12)}};sig=[-1 if t=='Z'else 1 for k,t,r in keys]
A=[];B=[]
for k,tw in enumerate(w['tensors']):
 shape=tuple(tw['shape']);assert shape==(len(qs[k]),dloc,len(qs[k+1]))
 assert tw['encoding']=='gzip-i4-le'
 raw=gzip.decompress(base64.b64decode(tw['data'],validate=True))
 assert hashlib.sha256(raw).hexdigest()==tw['sha256'] and len(raw)==4*np.prod(shape)
 T=np.frombuffer(raw,dtype='<i4').reshape(shape).astype(object)
 assert all(type(x)is int for x in T.flat)
 for l,j,r in zip(*np.nonzero(T)):assert qs[k][l]+sh[keys[j][1]]==qs[k+1][r]
 A.append(T);B.append(T[:,pp,:]*np.array(sig,dtype=object)[None,:,None])
# Pair geometry MPO with grouped face-pair operators (sum of constituent edges).
idx={xy:i for i,xy in enumerate(coords)};terms=[]
groups={(2,0):[((6+i,7+i),(i,i+1))for i in (0,2,4)],(0,1):[((5,11),(0,6))]}
flat=[]
for x,y in coords:
 for dx,dy in groups:
  X,Y=x+dx//2,y+dy
  if X>=nx or Y>=ny:continue
  a,b=idx[x,y],idx[X,Y]
  for I,J in groups[dx,dy]:
   flat.extend((x*ny+y,X*ny+Y,i,j)for i in I for j in J)
   for t,u in [('Z','Z'),('P','M'),('M','P')]:
    V=sum(P[i,t]for i in I);W=sum(P[j,u]for j in J)
    terms.append((a,b,F(V),F(W))if a<b else (b,a,F(W),F(V)))
assert sorted(flat)==sorted(es)
G=F(G);H=F(H)
cuts=[(['s']if k==0 else ['e']if k==N else ['s','e']+[j for j,(a,b,V,W)in enumerate(terms)if a<k<=b])for k in range(N+1)]
mpo=[]
for k in range(N):
 a={x:i for i,x in enumerate(cuts[k])};b={x:i for i,x in enumerate(cuts[k+1])};W=[]
 if 's'in a and 's'in b:W.append((a['s'],b['s'],G))
 if 'e'in a and 'e'in b:W.append((a['e'],b['e'],G))
 W.append((a['s'],b['e'],H))
 for j,(i,l,V,U)in enumerate(terms):
  if k==i:W.append((a['s'],b[j],V))
  elif k==l:W.append((a[j],b['e'],U))
  elif i<k<l:W.append((a[j],b[j],G))
 mpo.append((len(a),len(b),W))
physical=[sh[t]for k,t,p in keys]
t0=perf_counter()
n0,h0=charge_sparse(A,A,qs,qs,physical,mpo,G)
n1,h1=charge_sparse(A,B,qs,[[-q for q in v]for v in qs],physical,mpo,G)
r={'norm_self':str(n0),'H_self':str(h0),'norm_cross':str(n1),'H_cross':str(h1)}
ref=json.loads(Path(args.reference).read_text().splitlines()[-1])
assert all(r[k]==ref[k]for k in r)
print('checkerboard transfer all exact components match earlier independent receipt',args.witness,'global seconds',perf_counter()-t0)
print(json.dumps(r))
