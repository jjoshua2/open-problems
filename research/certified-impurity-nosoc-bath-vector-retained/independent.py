import json,gzip,base64,itertools,sys
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from collections import defaultdict
S=10**9
# Distinct spin-major local mode order: up(d0,d1,d2,b0,b1,b2), then down.
d=lambda i,s:6*s+i
b=lambda i,s:6*s+3+i
perm=[d(i,s)for i in range(3)for s in range(2)]+[b(i,s)for i in range(3)for s in range(2)]
def old(x):return sum(((x>>j)&1)<<i for i,j in enumerate(perm))
def occ(x,j):return (x>>j)&1
def act(x,ops):
 sign=1
 for j,create in reversed(ops):
  if occ(x,j)==create:return None
  sign*=(-1)**((x&((1<<j)-1)).bit_count());x^=1<<j
 return x,sign
def dagger(ops):return [(j,1-c)for j,c in reversed(ops)]
sf=[];sfself=[];ph=[]
for i in range(3):
 for j in range(3):
  op=[(d(i,0),1),(d(i,1),0),(d(j,0),0),(d(j,1),1)]
  (sf if i!=j else sfself).extend([op,dagger(op)])
 for j in range(i):
  op=[(d(i,0),1),(d(i,1),1),(d(j,0),0),(d(j,1),0)]
  ph.extend([op,dagger(op)])
def terms(x,ls,coef,absolute=False):
 v=defaultdict(int)
 for op in ls:
  q=act(x,op)
  if q:
   y,s=q
   v[y]+=coef*(1 if absolute else s)
 return {y:a for y,a in v.items()if a}
def local(x,mu,tau,retain):
 n=[[occ(x,d(i,s))for s in range(2)]for i in range(3)]
 dd=23*sum(a*c for a,c in n)+sum((15 if s!=t else 11)*n[i][s]*n[j][t]for i,j in itertools.combinations(range(3),2)for s,t in itertools.product(range(2),repeat=2))
 self_reserve=8*sum(sum(v)==1 for v in n)
 selfdiag=terms(x,sfself,4)
 assert set(selfdiag)<= {x} and -self_reserve<=selfdiag.get(x,0)<=0
 v=defaultdict(int);v[x]=(dd-self_reserve)*S//10-sum(mu[2*i+s]*n[i][s]for i in range(3)for s in range(2))
 for ops,coef,expected in [(sf,4,8),(ph,-4,4)]:
  absrow=terms(x,ops,abs(coef),True);actual=terms(x,ops,coef)
  assert x not in absrow and all(a==expected for a in absrow.values())and all(abs(a)<=absrow[y]for y,a in actual.items())
  # distinct SF and PH supports; source optional single ordering only smaller absolute.
  for y,a in absrow.items():
   if retain:assert y not in v;v[y]=-a*S//10
   else:v[x]-=a*S//10
 for i,s in itertools.product(range(3),range(2)):
  ops=[(d(i,s),1),(b(i,s),0)];hy=terms(x,[ops,dagger(ops)],tau[2*i+s])
  assert len(hy)<=1 and all(abs(a)==tau[2*i+s]for a in hy.values())
  for y,a in hy.items():assert y!=x and y not in v;v[y]=-abs(a)
 return dict(v)
def inertia(H,t):
 # Independent impurity-first integer Bareiss symmetric congruence.
 A=[[z-(t if i==j else 0)for j,z in enumerate(r)]for i,r in enumerate(H)]
 D=lcm(*(z.denominator for r in A for z in r))
 B=[[int(z*D)for z in r]for r in A];prev=1;neg=0;n=len(B)
 for k in range(n):
  p=B[k][k]
  assert p!=0, "zero pivot; no unverified inertia"
  neg+=p*prev<0
  for i in range(k+1,n):
   for j in range(i,n):
    z=p*B[i][j]-B[i][k]*B[k][j]
    q,r=divmod(z,prev);assert r==0
    B[i][j]=B[j][i]=q
  prev=p
 return neg
def run(src,w,retain):
 name=src['name'];assert name==w['name'];p=list(map(F,w['proposal']));n=(len(p)-2)//2;assert n in(9,19)
 r=[p[2:2+n],p[2+n:],p[2+n:]];mu=[int(p[0]*S)]*2+[int(p[1]*S)]*4
 assert F(mu[0],S)==p[0] and F(mu[2],S)==p[1]
 tau=w['tau_upper'];assert len(tau)==6
 for i in range(3):assert tau[2*i]==tau[2*i+1]>0 and F(tau[2*i]**2,S*S)>=sum(x*x for x in r[i])
 R={x:local(x,mu,tau,retain)for x in range(4096)}
 G=defaultdict(list)
 for x,row in R.items():
  c=((x&63).bit_count(),(x>>6).bit_count());G[c].append(x)
  for y,a in row.items():
   assert R[y][x]==a and (x==y or a<0)
   assert ((y&63).bit_count(),(y>>6).bit_count())==c
 assert len(G)==49 and len(w['witness'])==49 and max(map(len,G.values()))==400
 lm=[]
 for c,states in G.items():
  # Convert frozen old interleaved witness to independent spin-major enumeration.
  states=sorted(states,key=old);z=w['witness'][str(c)];ww=dict(zip(states,z['w']));lam=z['lam']
  assert len(ww)==len(states)and all(type(a)==int and a>0 for a in ww.values())
  mar=min(sum(v*ww[y]for y,v in R[x].items())-lam*ww[x]for x in states)
  assert mar>0;lm.append((lam,c,len(states),mar))
 localmin=min(lm)
 assert localmin==(w['local_min'][0],tuple(w['local_min'][1]),w['local_min'][2],w['local_min'][3])
 raw=src['data']['up'];assert raw==src['data']['down'] and raw[0][1]==[3,3,2]
 assert all(z==0 for j,z in enumerate(raw[0][0])if j not in (0,8,16))
 H=[]
 for i in range(3):
  e0=F(raw[0][0][8*i]);es=[];v=[]
  for E,V in raw[1]:
   assert E[1]==[] and V[1]==[3,2] and sum(bool(x)for x in V[0])==1 and all(V[0][j]==0 for j in (1,3,5))
   if V[0][2*i]:es.append(F(E[0][0]));v.append(F(V[0][2*i]))
  assert len(es)==n
  A=[[F(0)for _ in range(n+1)]for _ in range(n+1)]
  A[0][0]=e0+F(mu[2*i],S)
  for j in range(n):A[j+1][j+1]=es[j];A[0][j+1]=A[j+1][0]=v[j]-r[i][j]
  H.append(A)
 E=list(map(F,w['free_lowers']));assert len(E)==6*(n+1)and E==sorted(E)
 for t in set(E):
  # Earliest repeated endpoint rank sufficient for stronger all occurrences check.
  neg=2*sum(inertia(A,t)for A in H);assert neg<=E.index(t)
 reserve=F(1,10**10);grand=F(localmin[0],S)+sum(min(e,0)for e in E)-reserve;fixed=F(localmin[0],S)+sum(E[:38 if n==9 else 78])-reserve
 assert grand==F(w['grand'])and fixed==F(w['fixed'])
 print(name,retain,'all 4096 alternate literal-CAR rows',len(E),'impurity-first exact Bareiss ranks',str(grand),str(fixed),localmin,flush=True)
 return grand,fixed
def loadw(a):return json.loads(gzip.decompress(base64.b64decode(a)))
if __name__=='__main__':
 base=Path(sys.argv[1])if len(sys.argv)>1 else Path('.')
 src=json.loads((base/'parsed_hdf.json').read_text())
 for i,n in enumerate((9,19)):
  a=run(src[i],loadw((base/f'row{n}.b64').read_text()),False)
  b0=run(src[i],loadw((base/f'retained{n}.b64').read_text()),True)
  assert b0[0]>a[0]and b0[1]>a[1]
 print('all 16384 literal alternate CAR and 360 exact one-body lower ranks PASS')
