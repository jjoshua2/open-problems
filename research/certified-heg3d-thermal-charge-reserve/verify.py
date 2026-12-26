from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from functools import lru_cache
from pathlib import Path
import json
S=10**90
def up(x): return F(-((-x.numerator*S)//x.denominator),S)
def lo(x): return F(x.numerator*S//x.denominator,S)
def exp_pair(x):
 assert x>=0
 t=0
 while x>1:
  x/=2;t+=1
 s=sum(x**j/factorial(j) for j in range(101))
 tail=x**101/factorial(101)/(1-x/102)
 a,b=lo(s),up(s+tail)
 for i in range(t):a,b=lo(a*a),up(b*b)
 return a,b
def exp_upper(x):
 if x>=0:return exp_pair(x)[1]
 return up(1/exp_pair(-x)[0])
def atan(q,n):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(n));t=s+(-1)**n*q**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),40);c,d=atan(F(1,239),20);pl,ph=16*a-4*d,16*b-4*c
def root(x,n):
 s=10**20;l,h=0,s
 while F(h,s)**n<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,s)**n<=x:l=m
  else:h=m
 return F(l,s),F(h,s)

from collections import Counter
from math import prod
def logsmall(z,m=55):
 assert 1<=z<=2
 x=(z-1)/(z+1)
 s=2*sum(x**(2*j+1)/F(2*j+1)for j in range(m))
 return lo(s),up(s+2*x**(2*m+1)/((2*m+1)*(1-x*x)))
ln2=logsmall(F(2))
def logs(z):
 assert z>=1
 n=0
 while z>2:z/=2;n+=1
 a,b=logsmall(z)
 return lo(a+n*ln2[0]),up(b+n*ln2[1])
@lru_cache(None)
def shell(N,tau,K=6):
 parity=N==27
 points=Counter(sum(x*x for x in p)for p in product(range(-K,K+1),repeat=3)if not parity or sum(p)%2==0)
 n=27
 occupied=[]
 for q,m in sorted(points.items()):
  occupied.extend([q]*min(m,n-len(occupied)))
  if len(occupied)==n:break
 mu=max(occupied);assert mu<(K+1)**2
 H=Counter(occupied);V=points-H
 K0=sum(occupied)
 x=exp_upper(-1/tau)
 def powx(k):return up(x**k)
 th=up(1+2*sum(powx(j*j)for j in range(1,K+1))+2*powx((K+1)**2)/(1-powx(2*K+3)))
 tail=up(6*powx((K+1)**2-mu)*th*th/(1-powx(2*K+3)))
 def poly(M,sgn):
  a=[F(1)]+[F(0)]*n
  for q,m in sorted(M.items()):
   w=powx(sgn*(q-mu));wexp=[up(w**j)*comb(m,j)for j in range(min(n,m)+1)]
   for j in range(n,0,-1):
    a[j]=up(sum(a[j-k]*wexp[k]for k in range(min(j,m)+1)))
  return a
 h=poly(H,-1);v=poly(V,1)
 tailpow=[up(tail**j/factorial(j))for j in range(n+1)]
 for j in range(n,0,-1):v[j]=up(sum(v[j-k]*tailpow[k]for k in range(j+1)))
 z=up(sum(a*b for a,b in zip(h,v)))
 # grand partition drops matching constraint; ln bound is sum logs of each factor plus tail.
 lg=up(sum(m*logs(1+powx(mu-q))[1]for q,m in H.items())+sum(m*logs(1+powx(q-mu))[1]for q,m in V.items())+tail)
 return K0,mu,logs(z)[1],lg
A=json.loads(Path('inputs.json').read_text())
windows={'1/10':['880639301938851/100000000000000','880637310146637/100000000000000'],'1/4':['141392211999473/50000000000000','282781244083751/100000000000000'],'2/5':['8536168552907/6250000000000','68286988595099/50000000000000'],'1/2':['44940141090319/50000000000000','89874787290773/100000000000000'],'3/5':['60345101636449/100000000000000','30169667874167/50000000000000'],'3/4':['33400769049919/100000000000000','8348910360729/25000000000000'],'1':['11691075615727/100000000000000','5844199064613/50000000000000']}
reciprocal={'1':['4483423259833/2000000000000','122598967134643/50000000000000'],'2':['4465623593889/20000000000000','2018342882969/6250000000000'],'3':['1725647104067/100000000000000','400886405757/10000000000000'],'4':['13889299819/50000000000000','122452367387/100000000000000']}
C=list(map(F,['.898334805074170','.898347171162827']))
rows=[]
for R in A:
 N=int(R['id'].split('_')[1]);r=F(R['prior']['rs']);s=N//27;U=F(R['U']);V0=F(1,2) if N==27 else F(1)
 l=root(4*pl*N/(3*V0),3)[0];h=root(4*ph*N/(3*V0),3)[1]
 cmin=lo(2*pl**2/(h*h*r*r));cmax=up(2*ph**2/(l*l*r*r))
 lm=logs(F(comb(N,27)))[0]
 for tau in map(F,['.01','.05','.1','.25','.5','1','2','4','8','16']):
  K0,mu,lz,lg=shell(N,tau)
  def reserve(logZ,mix):
   q=(s*K0-tau*(s*logZ-mix))/N
   return [up(C0+r*(U-q*(cmin if q>=0 else cmax)))for C0 in C]
  ds=[reserve(lz,lm),reserve(lz,F(0)),reserve(lg,lm)]
  assert all(x>=0 for d in ds for x in d) and all(a<=b and a<=c for a,b,c in zip(*ds))
  def caps(W,d):return {b:str(up(min(2*x/F(y)for x,y in zip(d,vals))))for b,vals in W.items()}
  out=dict(id=R['id'],tau=str(tau),T_bounds=[str(lo(tau*cmin)),str(up(tau*cmax))],K0=s*K0,mu=mu,logZ=str(s*lz),logGrand=str(s*lg),logmix=str(lm),reserve=[[str(x)for x in d]for d in ds],real=[caps(windows,d)for d in ds],reciprocal=[caps(reciprocal,d)for d in ds])
  rows.append(out)
  print(R['id'],str(tau),'real .5',*[float(F(y['1/2'])) for y in out['real']],'recip1',*[float(F(y['1'])) for y in out['reciprocal']],flush=True)
print('ROWS='+json.dumps(rows,separators=(',',':')))

# Exact counts and comparisons; do not report Q=1 as physically informative.
l=root(72*pl,3)[0];h=root(72*ph,3)[1];qlo=2*pl/h;qhi=2*ph/l
assert qlo>1 and 15*qhi*qhi<16
counts={}
for N in (27,54):
 counts[N]=[]
 for Q in (1,2,3,4):
  L=[p for p in product(range(-4,5),repeat=3)if 0<sum(x*x for x in p) and (N==54 or sum(p)%2==0)]
  a=sum(sum(x*x for x in p)*qhi*qhi<=Q*Q for p in L);b=sum(sum(x*x for x in p)*qlo*qlo<=Q*Q for p in L)
  assert a==b;counts[N].append(a)
assert counts=={27:[0,12,54,134],54:[0,26,92,250]}
stats={z:0 for z in ['realMean','realEvent','recip','empty','realMix','recMix','realCanon','recCanon','realGroundLike','recGroundLike']}
for row in rows:
 N=int(row['id'].split('_')[1]);old=next(a['prior']for a in A if a['id']==row['id'])
 for b in windows:
  v,p,g=[F(x[b])for x in row['real']]
  stats['realMean']+=v<N-1
  if v<1:
   stats['realEvent']+=1;stats['realMix']+=v<p;stats['realCanon']+=v<g
   stats['realGroundLike']+=v<F(next(x['cap']for x in old['real']if x['b']==b))
 for Q in reciprocal:
  M=counts[N][int(Q)-1]
  if M==0:stats['empty']+=1;continue
  v,p,g=[F(x[Q])for x in row['reciprocal']]
  if v<M:
   stats['recip']+=1;stats['recMix']+=v<p;stats['recCanon']+=v<g
   stats['recGroundLike']+=v<F(next(x['cap']for x in old['reciprocal']if x['Q']==Q))
assert stats=={'realMean':280,'realEvent':205,'recip':87,'empty':40,'realMix':103,'recMix':47,'realCanon':205,'recCanon':87,'realGroundLike':2,'recGroundLike':2}
if Path('rows.json').exists():assert rows==json.loads(Path('rows.json').read_text())
print('EXACT STATISTICS',stats,counts)
