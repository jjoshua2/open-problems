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
 # Add one structured disjoint double response (01)(23), no new local operator columns.
 Dmatch=[(0,1),(2,3)]
 e1,e2=Dmatch
 i1,i2=pairs.index(e1)+1,pairs.index(e2)+1
 gp1=GG[i1][i1]//N0**2;gp2=GG[i2][i2]//N0**2
 assert gp1*N0**2==GG[i1][i1] and gp2*N0**2==GG[i2][i2]
 hp1=(HH[i1][i1]-2*num*int(tot)*N0*gp1)//N0**2
 hp2=(HH[i2][i2]-2*num*int(tot)*N0*gp2)//N0**2
 assert hp1*N0**2+2*num*int(tot)*N0*gp1==HH[i1][i1]
 assert hp2*N0**2+2*num*int(tot)*N0*gp2==HH[i2][i2]
 # Outer bonds between these two 32-spin paired states vanish by pair Mz0 and spin inversion,
 # for double-state diagonal only; offdiagonal full complement seam contraction retained.
 for r in GG:r.append(0)
 for r in HH:r.append(0)
 GG.append([0]*nn+[gp1*gp2]);HH.append([0]*nn+[hp1*gp2+gp1*hp2])
 Id=np.eye(48,dtype=object)
 for i,(a,b) in enumerate(pairs,1):
  c,d=[u for u in range(4)if u not in (a,b)];e=(a,b);f=(c,d)
  Bra={e:W[e],f:rr.T@W[f]@rr}
  M={u:g if u in e else Id for u in range(4)}
  def Bw(x,y):return Bra[x,y]if x<y else Bra[y,x].T
  if e in Dmatch:
   cross=int(np.sum(W[e]*(M[a]@W[e]@M[b].T)))*int(np.sum(Bra[f]*W[f]))
  else:
   # cycle a-b-k-l-a, bra edges a-b and k-l; ket b-k and l-a
   k=next(u for u in range(4)if tuple(sorted((b,u))) in Dmatch)
   l=next(u for u in range(4)if u not in (a,b,k))
   assert tuple(sorted((l,a))) in Dmatch and tuple(sorted((k,l)))==f
   cross=int(np.trace(Bw(a,b)@M[b]@w(b,k)@M[k].T@Bw(k,l)@M[l]@w(l,a)@M[a].T))
  HH[i][-1]=HH[-1][i]=cross
 nn+=1


 Q=next(z['coef']for z in expected if z['J_num']==num and z['J_den']==den)
 GN=sum(Q[i]*GG[i][j]*Q[j]for i in range(nn)for j in range(nn));HN=sum(Q[i]*HH[i][j]*Q[j]for i in range(nn)for j in range(nn))
 assert GN>0
 val=F(HN,GN*4*64*den)
 return dict(J_num=num,J_den=den,base=str(F(HH[0][0],GG[0][0]*4*64*den)),G=[[str(x)for x in r]for r in GG],H=[[str(x)for x in r]for r in HH],coef=Q,upper=str(val),upper_decimal=float(val),basis=[list(x)for x in pairs]+['double01_23'],local_norm=norm)
rows=[calc(9,10),calc(1,1)]
assert rows==expected
hist=json.loads(Path('matrices7.json').read_text())
for x,y in zip(hist,rows):
 assert x['G']==[z[:7]for z in y['G'][:7]] and x['H']==[z[:7]for z in y['H'][:7]]
 q7=x['coef'];g7=sum(q7[i]*int(x['G'][i][j])*q7[j]for i in range(7)for j in range(7));h7=sum(q7[i]*int(x['H'][i][j])*q7[j]for i in range(7)for j in range(7));assert F(h7,g7*4*64*x['J_den'])==F(x['upper'])
print('all2 exact 7D and 8D Gram/H and rational trials PASS',flush=True)
