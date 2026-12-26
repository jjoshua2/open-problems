import checker as a,prior_exact_verifier as prior
import json,math
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
assert a.DATA==prior.DATA
rr=json.load(open('result.json'));pairs=list(product(range(4),repeat=2))
def bit(m,i):return (m>>i)&1
def sector(m):return ((m&7).bit_count(),(m>>3).bit_count())
def act(m,ops):
 c=1
 for i,create in reversed(ops):
  if bool(m&(1<<i))==create:return None
  if (m&((1<<i)-1)).bit_count()%2:c=-c
  m^=1<<i
 return m,c
def conj(ops):return [(i,not b)for i,b in reversed(ops)]
def parse(q):
 e=[];eps=[];vs=[]
 for s in ('up','down'):
  m,b=q['data'][s]
  assert m[1]==[3,3,2]
  for i in range(9):
   if i not in [0,4,8]:assert m[0][2*i]==0
   assert m[0][2*i+1]==0
  e.extend(F(m[0][2*i])for i in [0,4,8])
  groups=[[]for k in range(3)]
  for info,w in b:
   assert len(info[0])==1 and w[1]==[3,2] and all(v==0 for v in w[0][1::2])
   nz=[j for j in range(3)if w[0][2*j]!=0];assert len(nz)==1
   groups[nz[0]].append((F(info[0][0]),F(w[0][2*nz[0]])))
  for g in groups:
   assert len(g)==int(q['name'].split('_')[1])
   eps.extend(x for x,_ in g);vs.append([v for _,v in g])
 return e,eps,vs
def local(e,expected):
 # Independent literal CAR matrix from actual vendor printed terms and four allowed interpretation variants.
 counts=defaultdict(int)
 for m in range(64):counts[sector(m)]+=1
 assert counts=={(i,j):math.comb(3,i)*math.comb(3,j)for i,j in pairs}
 DD={}
 for m in range(64):
  z=[[bit(m,i),bit(m,i+3)]for i in range(3)]
  DD[m]=sum(e[i]*bit(m,i)for i in range(6))+F(23,10)*sum(u*v for u,v in z)+F(3,2)*sum(z[i][0]*z[j][1]+z[i][1]*z[j][0]for i in range(3)for j in range(i+1,3))+F(11,10)*sum(z[i][0]*z[j][0]+z[i][1]*z[j][1]for i in range(3)for j in range(i+1,3))
 for ordered,selfterm in product((False,True),repeat=2):
  terms=[]
  for i,j in product(range(3),repeat=2):
   if i==j and not selfterm or i!=j and not ordered and i>j:continue
   op=[(i,True),(i+3,False),(j,False),(j+3,True)]
   terms.extend([(F(2,5),op),(F(2,5),conj(op))])
  for i in range(3):
   for j in range(i+1,3):
    op=[(i,True),(i+3,True),(j,False),(j+3,False)]
    terms.extend([(-F(2,5),op),(-F(2,5),conj(op))])
  H=[]
  for m in range(64):
   col=defaultdict(F);col[m]=DD[m]
   for w,o in terms:
    t=act(m,o)
    if t is not None:col[t[0]]+=w*t[1]
   H.append(col)
   if selfterm:assert col[m]==DD[m]-F(4,5)*sum(bit(m,i)and not bit(m,i+3)for i in range(3))
  for m,col in enumerate(H):
   for t,v in col.items():assert H[t][m]==v and (not v or sector(m)==sector(t))
   assert col[m]-sum(abs(v)for t,v in col.items()if t!=m)>=expected[sector(m)]+F(1,10**10)
 # Verify exact original conservative floor independently by class occupancy categories.
 L={}
 for m in range(64):
  local=[bit(m,i)+2*bit(m,i+3)for i in range(3)]
  count=[local.count(i)for i in range(4)]
  penalty=F(4,5)*(count[1]+count[2]+count[1]*count[2])+F(2,5)*count[0]*count[3]
  x=DD[m]-penalty-F(1,10**10);s=sector(m);L[s]=min(L.get(s,x),x)
 assert L==expected
 return 4*64
def objective(k,a,b):
 n=a+b
 if k=='N':return n
 if k=='P3-5':return int(3<=n<=5)
 if k.startswith('P')and k[1:].isdigit():return int(n==int(k[1:]))
 if k=='Sz2':return F((a-b)**2,4)
 if k=='PabsSz15':return int(abs(a-b)==3)
 if k=='PabsSz_ge1':return int(abs(a-b)>=2)
 if k=='Pbothspin':return int(a*b>0)
 if k=='P_one_species_full':return int(max(a,b)==3)
 if k=='Pspin_balanced':return int(a==b)
 if k=='P_N4_M1':return int(n==4 and abs(a-b)==2)
 if k=='charge4sq':return(n-4)**2
 raise ValueError(k)
old={}
for l in open('prior_replay.log'):
 if 'exact Gutzwiller grand/total U' in l:name=l.split()[0];old[name]={}
 elif ' bounds 'in l:
  k,_,lo,hi,*_=l.split();old[name][k]=(F(lo),F(hi))
for model,res in zip(a.DATA,rr):
 e,eps,v=parse(model);G=sum(min(F(0),x)for x in eps);assert G==F(res['free_bath'])
 L={k:F(res['local_floor'][str(k)])for k in pairs};ncheck=local(e,L);U=F(res['U'])
 # exact source coupling dyadic, rounded upward strict; independent closed Gram row sum formulas.
 W=list(map(F,res['hyb_up']))
 for x,vv in zip(W,v):
  norm=sum(t*t for t in vv)
  assert x*x>norm and (x-F(1,10**12))**2<=norm
 B={}
 for s in range(2):
  w=W[3*s:3*s+3];S=sum(w);S2=sum(t*t for t in w)
  B[s,0]=S2
  B[s,1]=max(S2-t*t+t*(S-t)for t in w)
  B[s,2]=max(w)*S
 assert {str(k):str(x)for k,x in B.items()}==res['norm_sq']
 A={}
 for p in pairs:
  gap=L[p]+G-U;assert gap==F(res['gaps'][str(p)])
  if gap<=0:continue
  neigh={}
  for s in range(2):
   for dt in [-1,1]:
    t=list(p);t[s]+=dt
    if 0<=t[s]<=3:neigh[tuple(t)]=B[s,min(t[s],p[s])]
  ss=sum(neigh.values())
  A[p]={j:(gap*gap if j==p else -ss if j in neigh else F(0))for j in pairs}
 assert list(map(str,A))==res['positive_rows'] and len(A)==9
 wins=nonwins=0
 for k,row in res['bounds'].items():
  c={p:F(objective(k,*p))for p in pairs};x=[]
  for sign,lam in zip([1,-1],a.DUAL[model['name']][k]):
   lam=list(map(F,lam));assert len(lam)==9 and min(lam)>=0
   eta=max(sign*c[p]-sum(t*A[b][p]for b,t in zip(A,lam))for p in pairs)
   for p in pairs:assert eta+sum(t*A[b][p]for b,t in zip(A,lam))>=sign*c[p]
   x.append(min(max(sign*t for t in c.values()),eta))
  lo,hi=-x[1],x[0];assert list(map(F,row['candidate']))==[lo,hi]
  pl,ph=old[model['name']].get(k,(min(c.values()),max(c.values())))
  assert list(map(F,row['prior']))==[pl,ph]
  x=max(lo,pl),min(hi,ph);assert list(map(F,row['selected']))==list(x)
  wins+=int(x[0]>pl)+int(x[1]<ph);nonwins+=int(x[0]==pl)+int(x[1]==ph)
 assert wins==9 and nonwins==25
 print(model['name'],'literal CAR variants/columns',ncheck,'16 local count strata, all six Gram rows,9 positive/seven nonpositive, 34 exact dual endpoints',wins,'wins',nonwins,'nonwins PASS')
