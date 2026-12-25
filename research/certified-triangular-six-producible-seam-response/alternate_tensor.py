import os,json,zlib,base64,hashlib
from itertools import product,combinations
from functools import lru_cache
from math import prod
from fractions import Fraction as F
import numpy as np
os.chdir('qmbl_triangular_seam_response')
N=20;raw=json.load(open('trial20.json'));h=zlib.decompress(base64.b64decode(raw['half']));assert hashlib.sha256(h).hexdigest()==raw['decoded_half_sha256'] and raw['sgn']==1
c=np.frombuffer(h,'<i2').astype(np.int64);v=np.r_[c,c[::-1]]
states=np.array([s for s in range(1<<N)if s.bit_count()==N//2],np.int64)
p=np.zeros(1<<N,np.int64);p[states]=v
E=[(4*y+x,4*Y+X)for y,x in product(range(5),range(4))for X,Y in [(x+1,y),(x,y+1),(x-1,y+1)] if 0<=X<4 and 0<=Y<5];assert len(E)==43
hv=np.zeros_like(v)
for i,j in E:
 f=((states>>i)^(states>>j))&1;hv+=(1-2*f)*v+2*f*p[states^(f*((1<<i)|(1<<j)))]
norm=int(v@v);en=int(v@hv);assert (norm,en)==(101935357370,-3970299751602)
assert len(v)*30000**2*129<2**63 and 129**2*norm<2**63
# real X=0, J=iY=1, Z=2. multiplication (a,b)-> (factor,component or None)
mult={(0,0):(1,None),(1,1):(-1,None),(2,2):(1,None),(0,1):(-1,2),(1,0):(1,2),(1,2):(-1,0),(2,1):(1,0),(0,2):(-1,1),(2,0):(1,1)}
def reduce_word(w):
 q={};sg=1
 for i,a in w:
  if i not in q:q[i]=a;continue
  s,b=mult[q[i],a];sg*=s
  if b is None:del q[i]
  else:q[i]=b
 return sg,tuple(sorted(q.items()))
@lru_cache(None)
def ex_reduced(w,ketH):
 # exact spin reversal and z-pi rotation constraints.
 a=[k for i,k in w]
 if sum(k!=2 for k in a)%2 or sum(k!=0 for k in a)%2:return 0
 if not ketH and a.count(1)%2:return 0 # transpose skew, local commuting distinct operators
 dst=states.copy();sg=np.ones(len(v),np.int64)
 for i,k in reversed(w):
  z=2*((dst>>i)&1)-1
  if k==2:sg*=z
  elif k==0:dst^=1<<i
  else:sg*=-z;dst^=1<<i
 return int((sg*p[dst])@(hv if ketH else v))
def expect(w,ketH=False):
 s,w=reduce_word(w);return s*ex_reduced(w,ketH)
def ww(a):return ()if a is None else (a,)
def tr(a):return -1 if a is not None and a[1]==1 else 1
@lru_cache(None)
def G(a,b):return tr(a)*expect(ww(a)+ww(b))
@lru_cache(None)
def P(a,b,i,k):return tr(a)*expect(ww(a)+((i,k),)+ww(b))
@lru_cache(None)
def H(a,b):
 # exact H O_b = O_b H + [H,O_b], independent local commutator
 out=expect(ww(a)+ww(b),True)
 if b is not None:
  for i,j in E:
   if b[0] not in (i,j):continue
   for c in range(3):
    term=((i,c),(j,c));sg=-1 if c==1 else 1
    out+=sg*(expect(ww(a)+term+ww(b))-expect(ww(a)+ww(b)+term))
 return tr(a)*out
# independently validate local operator convention with direct ψ vector action and direct H on representative columns.
def applyvec(label):
 if label is None:return p.copy()
 x,k=label;s=np.arange(1<<N,dtype=np.int64);z=2*((s>>x)&1)-1
 return p[s^(1<<x)] if k==0 else p[s^(1<<x)]*z if k==1 else p*z
def Hvec(q):
 x=np.arange(1<<N,dtype=np.int64);out=np.zeros_like(q)
 for i,j in E:
  f=((x>>i)^(x>>j))&1;out+=(1-2*f)*q+2*f*q[x^(f*((1<<i)|(1<<j)))]
 return out
for b in [None,(3,0),(16,1),(19,2)]:
 q=applyvec(b);Hq=Hvec(q)
 for a in [None,(3,0),(16,1),(19,2),(0,0),(16,2)]:
  qa=applyvec(a);assert G(a,b)==int(qa@q) and H(a,b)==int(qa@Hq)
  for i,k in [(3,0),(16,1),(19,2)]:
   x=np.arange(1<<N,dtype=np.int64);z=2*((x>>i)&1)-1
   Op=q[x^(1<<i)] if k==0 else q[x^(1<<i)]*z if k==1 else q*z
   assert P(a,b,i,k)==int(qa@Op)
print('independent local Pauli word/commutator 24 Gram/H and72 insertion spot checks PASS',flush=True)
# full tensor product expansions, no assumption of vanishing response terms; all H edges present.
def graph(W,L):
 ntiles=(W//4)*(L//5);g={}
 for x,y in product(range(W),range(L)):
  A=x//4+(W//4)*(y//5);i=x%4+4*(y%5)
  for X,Y in ((x+1,y),(x,y+1),(x-1,y+1)):
   if not(0<=X<W and 0<=Y<L):continue
   B=X//4+(W//4)*(Y//5);j=X%4+4*(Y%5)
   if A==B:continue
   if A>B:A0,B0,i0,j0=B,A,j,i
   else:A0,B0,i0,j0=A,B,i,j
   g.setdefault((A0,B0),[]).append((i0,j0))
 return ntiles,g
def contraction(W,L,response,double=None):
 n,g=graph(W,L)
 def terms(edge):
  a,b=edge;out=[]
  for i,j in g[edge]:
   for k in range(3):
    x=[None]*n;x[a]=(i,k);x[b]=(j,k);out.append((-1 if k==1 else 1,tuple(x)))
  return out
 bs=[[(1,(None,)*n)]]+[terms(e)for e in response]
 if double:
  A,B=double;assert not set(A)&set(B)
  bs.append([(a*b,tuple(x or y for x,y in zip(s,t)))for(a,s),(b,t)in product(terms(A),terms(B))])
 @lru_cache(None)
 def cross(edge,a,b,c,d):
  return sum((-1 if k==1 else 1)*P(a,b,i,k)*P(c,d,j,k)for i,j in g[edge]for k in range(3))
 def entry(l,r):
  gg=hh=0
  for (a,x),(b,y) in product(l,r):
   w=a*b;gs=[G(i,j)for i,j in zip(x,y)]
   z=[i for i in range(n)if not gs[i]]
   gg+=w*prod(gs)
   # one-tile H, remaining factors G.
   if len(z)<=1:
    for i in (z if z else range(n)):
     hh+=w*H(x[i],y[i])*prod(gs[j]for j in range(n)if j!=i)
   # every intertile raw bond, with two active tiles, remaining exact G.
   if len(z)<=2:
    for i,j in g:
     if any(k not in (i,j)for k in z):continue
     gg0=prod(gs[k]for k in range(n)if k not in (i,j))
     hh+=w*gg0*cross((i,j),x[i],y[i],x[j],y[j])
  return gg,hh
 Gm=[[0]*len(bs)for _ in bs];Hm=[[0]*len(bs)for _ in bs]
 for i,l in enumerate(bs):
  for j,r in enumerate(bs[:i+1]):
   gg,hh=entry(l,r);Gm[i][j]=Gm[j][i]=gg;Hm[i][j]=Hm[j][i]=hh
 print('full explicit tensor graph',W,L,'terms',list(map(len,bs)),'all G,H done',flush=True)
 return Gm,Hm
for W,L,name in [(4,10,'vertical'),(8,5,'horizontal')]:
 Gm,Hm=contraction(W,L,[(0,1)])
 ref=json.load(open('seam_'+name+'_rows.json'))[0]
 assert Gm==ref['G'] and Hm==ref['H']
 print('alternate entire pair matrices',name,'PASS',flush=True)
for W,L,R,D,name in [(8,10,[(0,1),(2,3),(0,2),(1,3)],[(0,1),(2,3)],'block'),(4,20,[(0,1),(1,2),(2,3)],[(0,1),(2,3)],'chain')]:
 Gm,Hm=contraction(W,L,R,D)
 if name=='block':
  ref=json.load(open('double_rows.json'));G0=ref['G'];H0=ref['H'];co=ref['coeff'];target=F(ref['site'])
 else:
  ref=json.load(open('transfer_rows.json'));G0=ref['chain80_G'];H0=ref['chain80_H'];co=ref['chain80_coeff'];target=F(ref['chain80_site'])
 assert [[F(z,norm**4)for z in row]for row in Gm]==[[F(z)for z in row]for row in G0]
 assert [[F(z,norm**4)for z in row]for row in Hm]==[[F(z)for z in row]for row in H0]
 Nn=sum(a*b*Gm[i][j]for i,a in enumerate(co)for j,b in enumerate(co));E0=sum(a*b*Hm[i][j]for i,a in enumerate(co)for j,b in enumerate(co))
 assert Nn>0 and F(E0,4*W*L*Nn)==target
 print('alternate all Gram/H',name,'PASS',str(target),flush=True)
