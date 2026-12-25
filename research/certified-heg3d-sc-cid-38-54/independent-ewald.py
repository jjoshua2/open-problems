from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from pathlib import Path
from functools import lru_cache
import sys,json,math
P=Path(sys.argv[1]);S=10**75
def iv(x):
 x=F(x)*S;return math.floor(x),math.ceil(x)
def lo(a):return F(a[0],S)
def hi(a):return F(a[1],S)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def minus(a,b):return plus(a,neg(b))
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v)//S,-(-max(v)//S)
def div(a,b):
 assert b[0]>0;v=[F(x*S,y)for x in a for y in b];return math.floor(min(v)),math.ceil(max(v))
def rt(a,k):
 def edge(x):
  x=F(x,S)*S**k;l=0;h=1
  while h**k<x:h*=2
  while h-l>1:
   m=(h+l)//2
   if m**k<=x:l=m
   else:h=m
  return l,l+(l**k!=x)
 return edge(a[0])[0],edge(a[1])[1]
def atan(k,m):
 a=sum(F((-1)**i,(2*i+1)*k**(2*i+1))for i in range(m));b=a+F((-1)**m,(2*m+1)*k**(2*m+1));return math.floor(min(a,b)*S),math.ceil(max(a,b)*S)
PI=minus(mul(iv(16),atan(5,70)),mul(iv(4),atan(239,30)))
# Independent direct alternating Taylor, no reciprocal exp, all shell radii through sqrt27.
def tail_series(x,integrated=False):
 assert 0<=lo(x)<=hi(x)<100
 term=iv(1);acc=term
 for j in range(1,401):
  term=neg(div(mul(term,x),iv(j)))
  acc=plus(acc,div(term,iv(2*j+1)) if integrated else term)
 nxt=neg(div(mul(term,x),iv(401)));nxt=div(nxt,iv(803)) if integrated else nxt
 assert nxt[1]<=0
 return acc[0]+nxt[0],acc[1]
xi=iv(-3)
for s,c in Counter(sum(v*v for v in p)for p in product(range(-3,4),repeat=3)if any(p)).items():
 x=mul(PI,iv(s));e=tail_series(x);ef=mul(mul(iv(2),rt(iv(s),2)),tail_series(x,True));erfc=minus(iv(1),ef);erfc=(max(0,erfc[0]),erfc[1]);assert erfc[0]<=erfc[1]
 xi=plus(xi,mul(iv(c),plus(div(erfc,rt(iv(s),2)),div(e,x))))
q=tail_series(PI);q3=tail_series(mul(iv(3),PI));q9=tail_series(mul(iv(9),PI));q16=tail_series(mul(iv(16),PI))
G=plus(iv(1),div(mul(iv(2),q),minus(iv(1),q3)))
tail=div(mul(mul(iv(12),q16),mul(G,G)),mul(PI,minus(iv(1),q9)))
xi=plus(xi,(0,tail[1]))
assert F('-2.837297480')<lo(xi)<hi(xi)<F('-2.837297479')
print('independent Ewald xi interval',float(lo(xi)),float(hi(xi)),'width',float(hi(xi)-lo(xi)),flush=True)
@lru_cache(None)
def geom(N):
 shell=Counter(sum(x*x for x in v)for v in product(range(-9,10),repeat=3));ss=sorted(e for e,c in shell.items()for _ in range(c));assert ss[N-1]<100;n=N//2;ef=ss[n-1];assert ss[n]>ef
 occ={v for v in product(range(-9,10),repeat=3)if sum(x*x for x in v)<=ef};assert len(occ)==n
 LL=rt(div(mul(mul(iv(4),PI),iv(N)),iv(3)),3)
 K0=2*sum(ss[:n]);EX=sum(F(1,sum((x-y)**2 for x,y in zip(a,b)))for a in occ for b in occ if a!=b)
 # ordered spatial pairs equal same-spin exchange aggregate over two species
 z=Counter(sum((x-y)**2 for x,y in zip(a,b))for a in occ for b in occ if a!=b)
 hf=f'1 1 {K0}\n'+''.join(f'{d} {-m}\n'for d,m in sorted(z.items()))
 assert hf==(P/'hf'/f'contract{N}.txt').read_text()
 sp=sorted(ss[:N]*2);assert len(sp)==2*N and sp[N-1]==ef
 prefix=[0]
 for v in sp:prefix.append(prefix[-1]+v)
 kfac=div(mul(iv(2),mul(PI,PI)),mul(LL,LL))
 K=mul(kfac,iv(F(K0,N)));C=min(lo(kfac)*N*(prefix[N+m]+prefix[N-m]-2*prefix[N])/m**2 for m in range(1,N+1));assert C>0
 gaps={s:lo(kfac)*(sum(ss[:n+s])+sum(ss[:n-s])-K0)/N for s in range(n+1)}
 return LL,occ,ef,K,C,gaps,EX
def energy(N,r,contract):
 dim,Z,T=map(int,contract[0].split());v=sum(F(int(w),Z*int(d))for d,w in (line.split()for line in contract[1:]));LL=mul(geom(N)[0],iv(r))
 K=div(mul(mul(iv(F(2*T,Z*N)),PI),PI),mul(LL,LL));V=div(iv(v/N),mul(PI,LL));return plus(plus(K,V),div(xi,mul(iv(2),LL)))
def sqrtup(x):return hi(rt(iv(x),2))
def sigma_sq(k0,k1):
 term=iv(1);acc=term;x=mul(iv(k0),iv(k0))
 for j in range(1,65):
  term=neg(div(mul(term,x),iv((2*j)*(2*j+3))));acc=plus(acc,term)
 nxt=neg(div(mul(term,x),iv(130*133)));assert nxt[1]<=0
 err=F(3,8)*(k1-k0);a=lo(acc)+lo(nxt)-err;b=hi(acc)+err
 return F(0)if a<=0<=b else min(a*a,b*b)
out=json.load(open(P/'propagated.json'));seen=Counter()
for row in out:
 N=int(row['id'].split('_')[1]);rs=F(row['id'].rsplit('_',1)[1]);tag='1'if rs==1 else '05';d=P/f'n{N}_c14_12k';e=energy(N,rs,(d/f'contraction{tag}.txt').read_text().splitlines());hf=energy(N,rs,(P/'hf'/f'contract{N}.txt').read_text().splitlines())
 assert F(row['exact_lower_trial'])<=lo(e)<=hi(e)<=F(row['exact_upper']);assert F(row['HF_lower'])<=lo(hf)<=hi(hf)<=F(row['HF_upper']);assert F(row['strict_HF_gain'])<=lo(hf)-hi(e)
 LL,occ,ef,K,C,gaps,EX=geom(N)
 B=rs**2*F(row['exact_upper'])+F(9,10)*rs-lo(K);assert B<=F(row['deltaT_scaled_upper'])
 maxS=max(s for s,g in gaps.items()if g<=B);assert maxS<=row['new_maxS']<=row['old_maxS'];x=min(F(1),sqrtup(B/C))
 kappa=div(mul(iv(2),PI),LL);scale=lo(mul(kappa,kappa))/2;escale=hi(mul(kappa,kappa))/2
 for rr in row['charge_updates']:
  q=tuple(rr['m']);ql=lo(mul(kappa,rt(iv(sum(x*x for x in q)),2)));qh=hi(mul(kappa,rt(iv(sum(x*x for x in q)),2)))
  plusq={tuple(a+b for a,b in zip(v,q))for v in occ};minusq={tuple(a-b for a,b in zip(v,q))for v in occ};outplus=plusq-occ;outminus=minusq-occ;assert len(outplus)==len(outminus)
  R=F(2*len(outplus),N);de=scale*(min(sum(x*x for x in v)for v in outplus|outminus)-ef);assert de>0
  t=min(x,B/de);cc=sqrtup(R*t)+sqrtup(R*(t+F(1,N)))
  empty=not (plusq&occ);diag=x if empty else 2*x;de2=ql*ql/8-escale*ef
  if empty and de2>0:diag=min(diag,sqrtup(B/de2)+sqrtup(B/de2+F(1,N)))
  kin=min(F(1),(diag+cc)**2);g=sigma_sq(ql,qh);four=min(F(1),B*qh**2/(3*rs*g))if g else F(1);assert min(kin,four)<=F(rr['upper'])<=F(rr['prior'])
  seen['charge']+=1;seen['strict']+=F(rr['upper'])<F(rr['prior'])
 print('independent Ewald/HF/spin/charge PASS',row['id'],'trial upper',row['exact_upper'],'HF gain',row['strict_HF_gain'],'maxS',maxS,flush=True);seen['cases']+=1
print(dict(seen))
