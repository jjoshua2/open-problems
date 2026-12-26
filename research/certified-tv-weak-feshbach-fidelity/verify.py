from itertools import product,combinations
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import comb,isqrt
from mpmath import iv
import json,sys
iv.dps=70
N=36;L=6;NF=13;ks=list(product(range(L),repeat=2));ix={k:i for i,k in enumerate(ks)};c=[2,1,-1,-2,-1,1]
ep=[-c[x]-c[y]for x,y in ks];occ=[i for i,x in enumerate(ep)if x<0];un=[i for i in range(N)if i not in occ];assert len(occ)==NF and sum(ep[i]for i in occ)==-28 and min(ep[i]for i in un)==0
assert tuple(sum(ks[i][a]for i in occ)%L for a in (0,1))==(0,0)
s=sum(1<<i for i in occ)
def op(s,i,create):
 if bool(s>>i&1)==create:return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
# literal ordered-q CAR column of N*W, W=occupied NN bond count.
col=defaultdict(int)
for i,j in combinations(occ,2):
 x,sg=op(s,i,False);x,t=op(x,j,False);sg*=t
 for u,v in ks:
  i0,j0=ks[i],ks[j];a=ix[((i0[0]+u)%L,(i0[1]+v)%L)];b=ix[((j0[0]-u)%L,(j0[1]-v)%L)]
  z=op(x,b,True)
  if z is None:continue
  y,t=z;z=op(y,a,True)
  if z is None:continue
  y,tt=z;col[y]+=sg*t*tt*(c[u]+c[v])
hist=Counter()
for y,z in col.items():
 if y!=s and z:
  assert y.bit_count()==NF and tuple(sum(ks[i][a]for i in range(N)if y>>i&1)%L for a in (0,1))==(0,0)
  d=sum(ep[i]for i in range(N)if y>>i&1)+28;assert d>=2;hist[d]+=z*z
D=F(col[s],N);var=F(sum(hist.values()),N*N);assert D==F(20,3) and var==F(125,36) and sum(v!=0 for v in col.values())==543
# independent antisymmetrized momentum matrix elements (no phase needed for squares)
def w(a,i):return c[(ks[a][0]-ks[i][0])%L]+c[(ks[a][1]-ks[i][1])%L]
def tot(a,b):return tuple((x+y)%L for x,y in zip(ks[a],ks[b]))
assert sum(4-w(i,j)for i,j in combinations(occ,2))==col[s]
alt=Counter();num=0
for i,j in combinations(occ,2):
 for a,b in combinations(un,2):
  if tot(a,b)!=tot(i,j):continue
  z=w(a,i)-w(b,i)
  if z:alt[ep[a]+ep[b]-ep[i]-ep[j]]+=z*z;num+=1
assert hist==alt and num==542
# exact kinetic eigenvalue multiplicities in all rank13 configurations
dp=[{} for _ in range(NF+1)];dp[0][0]=1
for e in ep:
 for k in range(NF,0,-1):
  for y,n in dp[k-1].items():dp[k][y+e]=dp[k].get(y+e,0)+n
assert min(dp[NF])==-28 and dp[NF][-28]==1 and sorted(dp[NF])[1]==-27 and sum(dp[NF].values())==comb(N,NF)
# exact free checker moment diagonal and off-diagonal variance in all-negative pair subset
assert all(ep[ix[((ks[i][0]+3)%6,(ks[i][1]+3)%6)]]==-ep[i]for i in occ)
mu0=F(4*NF,N*N);sig2=F(16*4*comb(NF,2),N**4);Omax=F(4*NF**2,N*N)
def floor(x):return F((x*10**12).__floor__(),10**12)
def ceil(x):return F((x*10**12).__ceil__(),10**12)
def sqrtup(x):assert x>=0;return F(isqrt(x.numerator*10**40//x.denominator)+1,10**20)
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
def lo(x):
 s,m,e,b=x._mpi_[0];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def hi(x):
 s,m,e,b=x._mpi_[1];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
U={F('.01'):F(-25140064832128288757,32400000060045636960)*N,F('.1'):F(-3075809975062689461,4049999976920513265)*N,F(1):F(-7925642945160633319,12960000105402242736)*N,F(10):F(-1259189336455545883661803510742417238833695802402080865211106189,7500000034493346725776654445915621382729955250387783730374651520)*N}
old={F('.01'):F(-125143,161280),F('.1'):F(-439,576),F(1):F(-1898387,2700000),F(10):F(-9018767,21600000)}
prior=json.loads(sys.argv[1]);coll=json.loads(sys.argv[2])
out=[];thermal=[];nonwins=[]
for V,upE in U.items():
 trial=-28+V*D;g=-27-upE
 if g<=0:
  nonwins.append({'V':str(V),'U':str(upE/N),'trial':str(trial/N),'free_complement_gap':str(g),'reason':'ground-isolation nonwin (bound not applied)'})
  continue
 # Kinetic positivity QHQ>=QKQ, same momentum restriction applies after full-sector uniqueness.
 resolvent=sum(F(n,N*N)/(F(-28+d)-upE) for d,n in hist.items())
 EL=trial-V*V*resolvent;assert EL/N>old[V] and EL<=upE
 f0=1/(1+V*V*var/g**2);f1=1/(1+V*V*resolvent/g);f2=1/(1+V*V*resolvent/(g+1));assert f2>f1>f0
 massbound=F(1)
 out.append({'V':str(V),'L':str(EL/N),'Lfloor12':str(floor(EL/N)),'U':str(upE/N),'oldL':str(old[V]),'gap_total':str(g),'gap_total_floor12':str(floor(g)),'momentum_complement_gap':str(g+1),'Feshbach_fidelity':str(f0),'weighted_fidelity':str(f1),'weighted_momentum_fidelity':str(f2),'weighted_momentum_fidelity_floor12':str(floor(f2)),'trial_total':str(trial),'resolvent_upper':str(resolvent)})
 for T in map(F,['0','.01','.025','.05','.1','.15','.2','.3','.5','1']):
  if T:
   Zexc=sum(n*iv.exp(v((upE-y)/T))for y,n in dp[NF].items()if y>-28)
   massbound=lo(1/(1+Zexc))
  else:massbound=F(1)
  p=f2*massbound;q=1-p;root=sqrtup(sig2*q)
  low=max(F(0),mu0*(1-q)-2*root);high=min(Omax,mu0+(Omax-mu0)*q+2*root)
  pr=next((x for x in prior if F(x['V'])==V and F(x['T'])==T),None)
  if pr:
   kineticP=max(F(0),1-F(pr['Kdeficit']));assert p>=kineticP or T>0 # ground comparison only
   cap0=next(F(x['selected'])for x in coll if x['L']==6 and F(x['V'])==V and F(x['T'])==T)
   cap=min(cap0,ceil(high));strict=cap<cap0
  else:kineticP=None;cap0=None;cap=ceil(high);strict=False
  thermal.append({'V':str(V),'T':str(T),'ground_mass_floor12':str(floor(massbound)),'free_fidelity_floor12':str(floor(p)),'budget_fidelity_floor12':str(floor(kineticP)) if kineticP is not None else None,'M2lower':str(floor(low)),'M2upper':str(ceil(high)),'prior_collective':str(cap0) if cap0 is not None else None,'selected':str(cap),'strict_vs_collective':strict})
 print('V',V,'lower/site',float(EL/N),'upper/site',float(upE/N),'fidelity',float(f2),flush=True)
print('HIST',json.dumps({str(k):v for k,v in sorted(hist.items())},separators=(',',':')))
print('ENERGY',json.dumps(out,separators=(',',':')))
print('THERMAL',json.dumps(thermal,separators=(',',':')))
print('NONWINS',json.dumps(nonwins,separators=(',',':')))
print('DP',json.dumps({str(k):v for k,v in sorted(dp[NF].items())},separators=(',',':')))
