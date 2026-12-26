from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt,factorial
import json,sys
from pathlib import Path
def read_packet():
 s=[]
 for l in sys.stdin:
  if l.strip()=='END':return json.loads(''.join(s))
  s.append(l.strip())
 raise ValueError('missing packet')
G=read_packet() if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text())
R=read_packet() if len(sys.argv)==1 else json.loads(Path(sys.argv[2]).read_text())
N=64
# Independent literal plaquette cover incidence on torus.
S=list(product(range(8),repeat=2));idx={p:i for i,p in enumerate(S)}
from collections import Counter
counts=Counter();sc=Counter()
for x,y in S:
 Q=[idx[(x+a)%8,(y+b)%8]for a,b in ((0,0),(1,0),(0,1),(1,1))]
 for i in Q:sc[i]+=1
 for i,j in combinations(Q,2):counts[tuple(sorted((i,j)))]+=1
assert set(sc.values())=={4}and len(counts)==256
for (i,j),v in counts.items():
 a,b=S[i];c,d=S[j];dx=min(abs(a-c),8-abs(a-c));dy=min(abs(b-d),8-abs(b-d))
 assert v==(2 if dx+dy==1 else 1)and (dx,dy) in ((0,1),(1,0),(1,1))
def ceil(x,s=1):return -((-x.numerator*s)//x.denominator)
def grid(x,s=10**24):return F(ceil(x,s),s)
def square_root_up(x):
 q=10**20;t=isqrt(x.numerator*q*q//x.denominator)+1
 assert (F(t-1,q))**2<=x<F(t,q)**2
 return F(t,q)
def ln_direct(x,n=32):
 assert x>=1;k=0
 while x>=2:k+=1;x/=2
 def at(y):
  z=(y-1)/(y+1)
  return sum((2*z**(2*j+1)/F(2*j+1)for j in range(n)),F(0))+2*z**(2*n+1)/((2*n+1)*(1-z*z))
 return k*at(F(2))+at(x)
def exp_direct(x,n=100):
 y=abs(x);partial=sum((y**j/factorial(j)for j in range(n+1)),F(0))
 if x<0:return grid(1/partial)
 assert y<n+2
 return grid(partial+y**(n+1)/factorial(n+1)/(1-y/(n+2)))
# Spectrum independent physical SWAP operator H scaled to 8 denJ integer.
def levels(J):
 n,m=J.denominator,J.numerator
 H=[[0]*16 for _ in range(16)]
 # each pair contribution c(2 SWAP−I), NN c=n, diagonal c=2m.
 for i,j in combinations(range(4),2):
  w=2*m if (i,j)in ((0,3),(1,2))else n
  for a in range(16):
   b=a if ((a>>i)^(a>>j))&1==0 else a^(1<<i)^(1<<j)
   H[a][b]+=2*w;H[a][a]-=w
 # Closed form independently group two pairs by s_A²,s_B² values 0/2, total S.
 L=[]
 for a,b in product((0,1),repeat=2):
  A=a*(a+1)+b*(b+1)
  for s in range(abs(a-b),a+b+1):L.append((F(s*(s+1)-A,4)+J*F(A-3,2),2*s+1))
 assert sum(m for z,m in L)==16
 T=[[int(i==j)for j in range(16)]for i in range(16)]
 for k in range(17):
  assert sum(T[i][i]for i in range(16))==sum(g*(v*8*n)**k for v,g in L)
  T=[[sum(T[i][l]*H[l][j]for l in range(16))for j in range(16)]for i in range(16)]
 return L
Ts=list(map(F,['1/100','1/40','1/20','1/10','1/5','1/2','1','2']))
bs=list(map(F,['1/2','1','2','3','4','5','6','8']))
# Exact support slope independent derivative optimum; use author grid for exact audit and alternate tighter log/exp for baseline no underenclosure.
def support(r):
 a=F(r['L'])-F(r['U']);b=F(r['B']);assert b>=0
 if a<=0:return F(1),F(0)
 if b==0:return F(0),1/a
 d=b+a*a;c=b/d
 if b>=3*a*a:k=2*b*a/(d*d)
 else:k=(a+square_root_up(d))/(2*d)
 return c,k
# Rational sample check including E<U, E>=L, near tangent optimum, and B=0/gap zero.
for b in map(F,[0,1,3,8,64]):
 for a in map(F,[1,2,8,20]):
  c,k=support({'L':str(a),'U':'0','B':str(b)})
  for j in range(-20,101):
   x=F(j,4)
   q=F(1)if x>=a else (F(0)if b==0 else b/(b+(a-x)**2))
   assert q<=c+k*max(x,0)
# No use of Jensen of nonconcave c(E).
assert (F(1,17)+F(1,5))/2>F(1,10)
D={};D_alt={};improved=0
for j in sorted({r['J']for r in G},key=F):
 J=F(j);L=levels(J);assert [[F(x),g]for x,g in R['specs'][j]['levels']]==[[v,g]for v,g in L]
 logs={}
 altlogs={}
 for b in bs:
  Z=sum(exp_direct(-b*v)*g for v,g in L);Ln=grid(ln_direct(Z),10**20);logs[b]=Ln
  Za=sum(exp_direct(-b*v,120)*g for v,g in L);La=grid(ln_direct(Za,48),10**20)
  assert La<=Ln;altlogs[b]=La
 assert logs=={F(b):F(v)for b,v in R['specs'][j]['logs']}
 U=F(next(r['U']for r in G if r['J']==j and r['mode']!='union'))
 for t in Ts:
  base=64*t*ln_direct(F(2));altbase=64*t*ln_direct(F(2),48)
  best=base;chosen=F(0);alt=altbase
  for b in bs:
   den=4-b*t
   if den<=0:continue
   num=64*logs[b]+b*U;assert num>=0
   val=t*num/den
   if val<best:best=val;chosen=b
   num=64*altlogs[b]+b*U;assert num>=0
   alt=min(alt,t*num/den)
  assert alt<=best
  r=R['delta'][j+'|'+str(t)];assert (base,best,chosen)==(F(r['base']),F(r['bound']),F(r['chosen']))
  D[j,t]=(base,best,chosen);D_alt[j,t]=(altbase,alt);improved+=best<base
print('all15 exact plaquette trace spectra, all120 exact log and entropy delta; improved',improved,flush=True)
strict=bl=eg=0;i=0
for r,s in zip(G,R['supports']):
 src=[r]if r['mode']!='union'else [x for x in G if x['J']==r['J']and x['r']==r['r']and x['mode']!='union']
 vals=[support(x)for x in src];c=max(x for x,k in vals);k=max(k for x,k in vals);assert c==F(r['cap'])==F(s['ground']) and k==F(s['slope'])
 assert (s['J'],s['r'],s['mode'])==(r['J'],r['r'],r['mode'])
 for t in Ts:
  a,b,beta=D[r['J'],t];old=min(F(1),c+k*a);new=min(F(1),c+k*b)
  z=R['rows'][i];i+=1
  assert (z['J'],z['r'],z['mode'],F(z['T']))==(r['J'],r['r'],r['mode'],t)
  assert (F(z['baseline']),F(z['thermal']),int(z['outward']),z['strict'],z['entropy_gain'],F(z['beta']))==(grid(old,10**12),grid(new,10**12),ceil(new,10**9),new<1,new<old,beta)
  aa,bb=D_alt[r['J'],t];assert min(F(1),c+k*bb)<=new and min(F(1),c+k*aa)<=old
  strict+=new<1;bl+=old<1;eg+=new<old
assert (i,strict,bl,eg,improved)==(1080,596,581,596,90)
print('all1080 exact rows, baseline 581, new596 strict, all596 stronger, 15 newly strict, 484 nonwins PASS')
