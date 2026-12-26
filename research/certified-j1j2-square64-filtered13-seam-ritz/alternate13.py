import numpy as np
from scipy.sparse import coo_matrix
from itertools import combinations,product
from fractions import Fraction as F
from functools import lru_cache
import json,hashlib,base64,zlib
from pathlib import Path
N=16;L=4;P=list(product(range(L),repeat=2));I={p:i for i,p in enumerate(P)}
s=np.arange(2**16,dtype=np.int64)
seed=json.loads(Path('seed.json').read_text());raw=zlib.decompress(base64.b64decode(seed['armor']))
assert hashlib.sha256(raw).hexdigest()==seed['raw16_sha']
q=np.frombuffer(raw,dtype='<i2').astype(np.int64)
assert len(q)==2**16 and hashlib.sha256(q.astype('<i8').tobytes()).hexdigest()==seed['raw64_sha']=='a9ded0ba8724d9889cadab729fdee3c3efc67e2a5279b46b68fcdc82b118de9e'
ss=np.array([sum(1<<i for i in c)for c in combinations(range(16),8)],np.int64)
assert np.count_nonzero(q[np.setdiff1d(s,ss)])==0 and np.array_equal(q,q[s^65535])
norm=sum(int(v)**2 for v in q);assert norm==seed['norm']==17179718112
B1={}
for i,(x,y) in enumerate(P):
 for dx,dy in [(1,0),(0,1)]:
  if (x+dx,y+dy)in I:B1[i,I[x+dx,y+dy]]=1
rr=[];cc=[];val=[];di=np.zeros(len(s),np.int64)
for i,j in B1:
 f=((s>>i)^(s>>j))&1;ii=np.flatnonzero(f);ts=s[ii]^(1<<i)^(1<<j)
 rr.extend(ii);cc.extend(ts);val.extend([2]*len(ii));di+=1-2*f
rr.extend(range(len(s)));cc.extend(range(len(s)));val.extend(di)
K1=coo_matrix((val,(rr,cc)),shape=(len(s),len(s)),dtype=np.int64).tocsr()
tot=int(np.dot(q,K1@q));assert tot==-631471793536 and 72*norm<2**63
def apply(q,i,a):
 f=((s>>i)&1);r=s^(1<<i)
 if a==0:return q[r]
 if a==1:return (1-2*f)*q[r]
 return (1-2*f)*q
expected=json.loads(Path('matrices8.json').read_text())
# Independent ladder operator representation: raw spin dot Z Z +2(PM+MP).
# Fixed magnetization supports permit exact int64 restricted matrix multiplications.
def la(v,i,a):
 bit=1<<i;r=s^bit
 if a==0:return np.where((s&bit)==0,v[r],0) # P raises
 if a==1:return np.where((s&bit)!=0,v[r],0) # M lowers
 return (1-2*((s>>i)&1))*v
vv=np.column_stack([q]+[la(q,i,a)for a in range(3)for i in range(16)])
sectorvec=[8]+[7]*16+[9]*16+[8]*16
support={n:np.array([sum(1<<i for i in k)for k in combinations(range(16),n)],np.int64)for n in (7,8,9)}
lab={n:np.flatnonzero(np.array(sectorvec)==n)for n in support}
G=vv.T@vv;H=vv.T@(K1@vv)
assert int(G[0,0])==norm and int(H[0,0])==tot
assert not np.any(G[0,1:]) and not np.any(G[1:,0]) and np.array_equal(G,G.T)
PP={}
for a in range(1,49):
 t,i=divmod(a-1,16);delta=(-1 if t==0 else 1 if t==1 else 0)
 P=np.zeros((49,49),np.int64)
 for n,B in lab.items():
  m=n+delta
  if m not in lab:continue
  A=lab[m];target=support[m]
  if t==0:
   vv2=np.where((target&(1<<i))[:,None]==0,vv[np.ix_(target^(1<<i),B)],0)
  elif t==1:
   vv2=np.where((target&(1<<i))[:,None]!=0,vv[np.ix_(target^(1<<i),B)],0)
  else:vv2=(1-2*((target>>i)&1))[:,None]*vv[np.ix_(target,B)]
  P[np.ix_(A,B)]=vv[np.ix_(target,A)].T@vv2
 assert P[0,0]==0
 PP[a]=P
for i in range(16):
 assert np.array_equal(PP[i+1].T,PP[i+17])
 assert np.array_equal(PP[i+33].T,PP[i+33])
print('ALTERNATE LOCAL',norm,tot,flush=True)
# Actual diagonal-sublattice tile map from audited source.
part={};bonds={};
for parity in [0,1]:
 for u in range(8):
  for v in range(4):
   x=(parity+u+v)%8;y=(u-v)%8;p=(x,y);assert p not in part
   part[p]=(2*parity+u//4,I[u%4,v])
assert len(part)==64
internal={b:[]for b in range(4)};seams={p:[]for p in combinations(range(4),2)}
seen=set()
for i in part:
 for delta,k in [((1,0),1),((0,1),1),((1,1),2),((1,-1),2)]:
  j=((i[0]+delta[0])%8,(i[1]+delta[1])%8); pair=tuple(sorted((i,j)));assert pair not in seen;seen.add(pair)
  # literal positive displacement listing; actual period seam retained
  a,x=part[i];b,y=part[j]
  if a==b:internal[a].append((x,y,k))
  else:
   if a>b:a,b,x,y=b,a,y,x
   seams[a,b].append((x,y,k))
assert sum(len(x)for x in internal.values())==96 and sum(len(x)for x in seams.values())==160
assert all({tuple(sorted((x,y)))for x,y,k in z}==set(B1) and all(k==2 for x,y,k in z)for z in internal.values())
print('GEOMETRY',[(k,len(v),sum(z[2]==1 for z in v),sum(z[2]==2 for z in v))for k,v in seams.items()],flush=True)
N0=int(norm);g=G[1:,1:].astype(object);hh=H[1:,1:].astype(object)
ll=np.stack([PP[a][1:,0]for a in range(1,49)],axis=1).astype(object)
rr=np.stack([PP[a][0,1:]for a in range(1,49)],axis=0).astype(object)
p_rows={a:[[ (int(j),int(PP[a+1][i+1,j+1]))for j in np.flatnonzero(PP[a+1][i+1,1:])]for i in range(48)]for a in range(48)}
def calc(num,den):
 W={};terms={}
 for k,z in seams.items():
  w=np.zeros((48,48),dtype=object)
  for i,j,a in z:
   z0=den if a==1 else num
   for s1,s2,sign in [(0,1,2),(1,0,2),(2,2,1)]:
    w[16*s1+i,16*s2+j]+=sign*z0
  W[k]=w
  terms[k]=[(int(a),int(b),int(w[a,b]))for a,b in zip(*np.nonzero(w))]
 def w(a,b):return W[a,b]if a<b else W[b,a].T
 pairs=list(W);nn=1+len(pairs)
 GG=[[0]*nn for _ in range(nn)];HH=[[0]*nn for _ in range(nn)]
 GG[0][0]=N0**4;HH[0][0]=4*num*int(tot)*N0**3
 for i,k in enumerate(pairs,1):
  z=W[k];gpair=int(np.sum(z*(g@z@g.T)));GG[i][i]=gpair*N0*N0
  # offdiag H base/response exactly norm; direct local matrix check.
  cross=int(np.sum(z*(rr@z@rr.T))); # rr rows op insertion acting on response; compare G for orientation using ll P[response,0]
  # <base|K|v> direct contraction with rr at both endpoints, equal gpair.
  assert cross==gpair
  HH[i][0]=HH[0][i]=GG[i][i]
  hpair=int(np.sum(z*(hh@z@g.T+g@z@hh.T)))
  val=num*(hpair*N0*N0+2*int(tot)*N0*gpair)
  # full H_seam same pair, including all neutral Pauli components and actual signs
  zi=terms[k];c=0
  for a,b,t in zi:
   p1=p_rows[a];p2=p_rows[b];u=0
   for x,y,wgt in zi:
    for xp,xx in p1[x]:
     for yp,yy in p2[y]:
      zz=z[xp,yp]
      if zz:u+=wgt*xx*yy*int(zz)
   c+=t*u
  HH[i][i]=val+c*N0*N0
 for i,k in enumerate(pairs,1):
  for j,l in enumerate(pairs,1):
   if j<=i:continue
   common=set(k)&set(l)
   if not common:continue
   B=next(iter(common));A=next(iter(set(k)-common));C=next(iter(set(l)-common))
   U=w(A,B)@g@w(B,C)
   T=ll@w(A,C)@rr
   HH[i][j]=HH[j][i]=int(np.sum(U*T))*N0
 from flint import fmpz_mat
 from scipy.linalg import eigh
 C0=np.array(json.loads(Path('filter.json').read_text()),dtype=object)
 C=np.zeros((48,48),dtype=object);C[:16,16:32]=2*(C0[:16,:16]-C0[16:32,16:32]);C[16:32,:16]=C[:16,16:32];C[32:,32:]=2*C0[32:,32:]
 scale=2**23
 def fm(A):return fmpz_mat([[int(z)for z in row]for row in A])
 def match(z):return [(u,v,fm(W))for u,v,W in z]
 wp={e:w(*e)for e in pairs}
 configs=[match([])]+[match([(a,b,wp[a,b])])for a,b in pairs]+[match([(0,1,wp[0,1]),(2,3,wp[2,3])])]
 configs+= [match([(0,1,C)]),match([(2,3,C)]),match([(0,1,C),(2,3,wp[2,3])]),match([(0,1,wp[0,1]),(2,3,C)]),match([(0,1,C),(2,3,C)])]
 def active(Q):return {k for u,v,_ in Q for k in (u,v)}
 def compile_contr(A,B):
  actA,actB=active(A),active(B)
  edges=[(a,b,X)for a,b,X in A]+[(a+4,b+4,X)for a,b,X in B]+[(u,u+4,u)for u in range(4)]
  adj={u:[]for u in range(8)}
  for a,b,X in edges:adj[a].append((b,X,False));adj[b].append((a,X,True))
  visited=set();paths=[]
  for u in sorted(range(8),key=lambda u:(len(adj[u]),-u)):
   if u in visited:continue
   p=[];cur=u;prev=-1
   while True:
    visited.add(cur)
    nxt=[(v,X,T)for v,X,T in adj[cur]if v!=prev]
    if not nxt:break
    v,X,T=nxt[0];p.append((X,T))
    if v==u:break
    assert v not in visited
    prev,cur=cur,v
   paths.append((p,len(adj[u])==2))
  assert len(visited)==8
  def sub(M,u):
   a=slice(1,None)if u in actA else slice(0,1);b=slice(1,None)if u in actB else slice(0,1)
   return fm(M[a,b])
  base={u:sub(G,u)for u in range(4)};h0={u:sub(H,u)for u in range(4)}
  pp={(u,a):sub(PP[a+1],u)for u in range(4)for a in range(48)}
  # Contract connected paths and cycles, singleton inactive dimensions 1; exact.
  def ev(changes):
   prod=1
   for path,cycle in paths:
    z=None
    for X,T in path:
     if isinstance(X,int):M=changes.get(X,base[X])
     else:M=X
     if T:M=M.transpose()
     z=M if z is None else z*M
    assert z is not None and z.nrows()==z.ncols()
    if cycle:prod*=sum(int(z[i,i])for i in range(z.nrows()))
    else:assert z.nrows()==1;prod*=int(z[0,0])
    if not prod:break
   return prod
  return ev,h0,pp
 def elems(i,j):
  ev,h0,p=compile_contr(configs[i],configs[j]);gv=ev({});hv=sum(num*ev({u:h0[u]})for u in range(4))
  for (u,v),zz in terms.items():
   for a,b,t in zz:hv+=t*ev({u:p[u,a],v:p[v,b]})
  return gv,hv
 n=len(configs);gf=[[0]*n for _ in range(n)];hf=[[0]*n for _ in range(n)]
 hist=json.loads(Path('matrices8.json').read_text());row=next(r for r in hist if r['J_num']==num)
 for i in range(8):
  for j in range(8):gf[i][j]=int(row['G'][i][j]);hf[i][j]=int(row['H'][i][j])
 # Recompute key legacy entries with generic graph contraction, all actual edges.
 for i,j in [(7,7),(2,7),(1,7),(3,4),(1,1),(0,1),(0,0)]:
  assert elems(i,j)==(gf[i][j],hf[i][j]),(i,j)
 for i in range(8,n):
  for j in range(i+1):
   gf[i][j],hf[i][j]=elems(i,j);gf[j][i]=gf[i][j];hf[j][i]=hf[i][j]
  print('DONE_ROW',num,i,flush=True)
 expected13=json.loads(Path('matrices13.json').read_text())
 e=next(r for r in expected13 if r['J_num']==num)
 assert [[str(z)for z in row]for row in gf]==e['G'] and [[str(z)for z in row]for row in hf]==e['H']
 qq=[int(v)for v in e['coef']]
 GN=sum(qq[i]*gf[i][j]*qq[j]for i in range(n)for j in range(n));HN=sum(qq[i]*hf[i][j]*qq[j]for i in range(n)for j in range(n))
 assert GN>0 and F(HN,GN*256*den)==F(e['upper'])
 print('13D all integers PASS',num,den,flush=True)
 return None
calc(9,10);calc(1,1)
