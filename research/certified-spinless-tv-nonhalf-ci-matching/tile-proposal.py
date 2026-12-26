import numpy as np,itertools as it,json
from scipy.linalg import eigh
from fractions import Fraction as F
N=36;L=6;V=10
tiles=[[((3*Y+y)*6+3*X+x)for y in range(3)for x in range(3)]for Y,X in it.product(range(2),repeat=2)]
own={i:(t,j)for t,T in enumerate(tiles)for j,i in enumerate(T)};assert len(own)==36
edges=set()
for i in range(N):
 x,y=i%6,i//6
 for dx,dy in ((1,0),(0,1)):edges.add(tuple(sorted((i,((y+dy)%6)*6+(x+dx)%6))))
E=[(i,j)for i,j in it.combinations(range(9),2)if abs(i%3-j%3)+abs(i//3-j//3)==1]
outer=[(a,b)for a,b in sorted(edges)if own[a][0]!=own[b][0]];assert len(outer)==24
def model(n):
 st=[sum(1<<i for i in p)for p in it.combinations(range(9),n)];ix={s:i for i,s in enumerate(st)}
 K=np.zeros((len(st),len(st)),np.int64);D=np.zeros(len(st),np.int64);Z=np.array([[(s>>i)&1 for i in range(9)]for s in st],np.int64)
 for i,j in E:
  D+=Z[:,i]*Z[:,j];mask=(1<<j)-(1<<(i+1))
  for c,s in enumerate(st):
   if ((s>>i)^(s>>j))&1:K[ix[s^((1<<i)|(1<<j))],c]-=(-1)**((s&mask).bit_count())
 assert np.array_equal(K,K.T)
 return st,K,D,Z
dat=[model(n)for n in (3,3,3,4)]
rng=np.random.default_rng(991)
best=None
for start in range(8):
 d=np.zeros(N)
 for t,T in enumerate(tiles):
  n=(3,3,3,4)[t];phase=(-1)**(start//4);fav=[i for i in T if (-1)**((i%6+i//6)%2)==phase];alt=[i for i in T if i not in fav]
  if start%4==0:d[fav]=n/len(fav)
  else:d[rng.choice(fav,n,replace=False)]=1
 def one(t,d):
  st,K,D,Z=dat[t];p=np.zeros(9)
  for a,b in outer:
   i,j=own[a],own[b]
   if i[0]==t:p[i[1]]+=V*d[b]
   if j[0]==t:p[j[1]]+=V*d[a]
  H=K+np.diag(V*D+Z@p);e,v=eigh(H,subset_by_index=[0,0]);return v[:,0]
 for k in range(45):
  vs=[one(t,d)for t in range(4)];actual=np.zeros(N)
  e=0
  for t,v in enumerate(vs):
   st,K,D,Z=dat[t];actual[tiles[t]]=(v*v)@Z;e+=v@K@v+V*(v*v)@D
  e+=V*sum(actual[a]*actual[b]for a,b in outer)
  if best is None or e<best[0]:best=(e,[v.copy()for v in vs])
  d=.55*d+.45*actual
 print('trial',start,e/N,flush=True)
e,vs=best
print('BEST',e/N,flush=True)
out=[];dd=[None]*N;Ktot=Dtot=F(0)
for t,v in enumerate(vs):
 st,K,D,Z=dat[t];w=np.rint(v*10**8).astype(np.int64);norm=sum(int(c)**2 for c in w)
 Kx=sum(int(w[i])*int(K[i,j])*int(w[j])for i,j in zip(*np.nonzero(K)));Dx=sum(int(w[i])**2*int(D[i])for i in range(len(w)))
 nt=[F(sum(int(w[i])**2*int(Z[i,j])for i in range(len(w))),norm)for j in range(9)]
 Ktot+=F(Kx,norm);Dtot+=F(Dx,norm)
 for i,x in zip(tiles[t],nt):dd[i]=x
 out.append(dict(tile=tiles[t],q=w.tolist(),n=(3,3,3,4)[t],norm=str(norm),K=str(F(Kx,norm)),D=str(F(Dx,norm)),density=list(map(str,nt))))
Dtot+=sum(dd[a]*dd[b]for a,b in outer)
U=(Ktot+V*Dtot)/N
row=dict(V=V,tiles=out,K=str(Ktot/N),C=str(Dtot/N),U=str(U))
print('EXACT',float(U),float(Ktot/N),float(Dtot/N),flush=True)
print('ROW',json.dumps(row,separators=(',',':')))
