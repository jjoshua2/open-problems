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
xi=iv(-4)
for s,c in Counter(sum(v*v for v in p)for p in product(range(-3,4),repeat=2)if any(p)).items():
 x=mul(PI,iv(s));ef=mul(mul(iv(2),rt(iv(s),2)),tail_series(x,True));erfc=minus(iv(1),ef);erfc=(max(0,erfc[0]),erfc[1]);assert erfc[0]<=erfc[1]
 xi=plus(xi,mul(iv(2*c),div(erfc,rt(iv(s),2))))
q=tail_series(PI);q3=tail_series(mul(iv(3),PI));q9=tail_series(mul(iv(9),PI));q16=tail_series(mul(iv(16),PI))
G=plus(iv(1),div(mul(iv(2),q),minus(iv(1),q3)))
tail=div(mul(mul(iv(8),q16),G),mul(PI,minus(iv(1),q9)))
xi=plus(xi,(0,tail[1]));print('independent planar Ewald xi interval',float(lo(xi)),float(hi(xi)),'width',float(hi(xi)-lo(xi)),flush=True)
@lru_cache(None)
def geom(N):
 shell=Counter(sum(x*x for x in v)for v in product(range(-13,14),repeat=2));ss=sorted(e for e,c in shell.items()for _ in range(c));assert ss[N-1]<196;n=N//2;ef=ss[n-1];assert ss[n]>ef
 occ={v for v in product(range(-13,14),repeat=2)if sum(x*x for x in v)<=ef};assert len(occ)==n
 LL=rt(mul(PI,iv(N)),2)
 K0=2*sum(ss[:n]);z=Counter(sum((x-y)**2 for x,y in zip(a,b))for a in occ for b in occ if a!=b)
 hf=f'1 1 {K0}\n'+''.join(f'{d} {-m}\n'for d,m in sorted(z.items()));assert hf==(P/'hf'/f'contract{N}.txt').read_text()
 sp=sorted(ss[:N]*2);assert len(sp)==2*N and sp[N-1]==ef;prefix=[0]
 for v in sp:prefix.append(prefix[-1]+v)
 kfac=div(mul(iv(2),PI),iv(N));K=mul(kfac,iv(F(K0,N)))
 C=min(lo(kfac)*N*(prefix[N+m]+prefix[N-m]-2*prefix[N])/m**2 for m in range(1,N+1));assert C>0
 gaps={s:lo(kfac)*(sum(ss[:n+s])+sum(ss[:n-s])-K0)/N for s in range(n+1)}
 return LL,occ,ef,K,C,gaps,kfac
def energy(N,r,contract):
 dim,Z,T=map(int,contract[0].split());v=iv(0)
 for line in contract[1:]:
  d,w=map(int,line.split());v=plus(v,div(iv(F(w,Z*N)),rt(iv(d),2)))
 LL=mul(geom(N)[0],iv(r));K=div(mul(iv(F(2*T,Z*N)),PI),iv(N*r*r));return plus(plus(K,div(v,LL)),div(xi,mul(iv(2),LL)))
def sqrtup(x):return hi(rt(iv(x),2))
def sqrtlo(x):return lo(rt(iv(x),2))
a=F(27,25);I=F(18,35);const=F(3,5)/a+a*I;assert const==F(8749,7875)
def caps(N,r,U):
 LL,occ,ef,K,C,gaps,kfac=geom(N);B=r*r*U+const*r-lo(K);assert B>=0
 maxS=max(s for s,g in gaps.items()if g<=B);x=min(F(1),sqrtup(B/C));scale=lo(kfac);escale=hi(kfac)
 out={}
 for m in[(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(4,0),(5,0),(6,0),(8,0)]:
  m2=sum(i*i for i in m);ql=sqrtlo(F(4*m2,N)*lo(PI));qh=sqrtup(F(4*m2,N)*hi(PI));plusq={tuple(a+b for a,b in zip(v,m))for v in occ};minusq={tuple(a-b for a,b in zip(v,m))for v in occ}
  outplus=plusq-occ;outminus=minusq-occ;assert len(outplus)==len(outminus)>0
  R=F(2*len(outplus),N);de=scale*(min(sum(x*x for x in v)for v in outplus|outminus)-ef);assert de>0
  frac=min(x,B/de);cc=sqrtup(R*frac)+sqrtup(R*(frac+F(1,N)));empty=not (plusq&occ);diag=x if empty else 2*x;de2=ql*ql/8-escale*ef
  if empty and de2>0:diag=min(diag,sqrtup(B/de2)+sqrtup(B/de2+F(1,N)))
  kin=min(F(1),(diag+cc)**2);weight=2*(1/qh-a*I);four=min(F(1),B/(r*weight))if weight>0 else F(1)
  out[m]=(min(kin,four),kin,four)
 return maxS,B,out
seen=Counter()
for row in json.load(open(P/'results.json')):
 N=int(row['id'].split('_')[1]);rs=F(row['id'].rsplit('_',1)[1]);tag=str(float(rs))if rs<1 else str(rs);d=P/f'n{N}_c64';e=energy(N,rs,(d/f'contraction{tag}.txt').read_text().splitlines());hf=energy(N,rs,(P/'hf'/f'contract{N}.txt').read_text().splitlines())
 assert F(row['lower_trial'])<=lo(e)<=hi(e)<=F(row['upper'])and F(row['HF_lower'])<=lo(hf)<=hi(hf)<=F(row['HF_upper']);assert F(row['HF_gain'])<=lo(hf)-hi(e)
 if row['earlier_upper'] is not None:assert F(row['strict_gain'])==F(row['earlier_upper'])-F(row['upper'])>0;seen['wins']+=1
 else:seen['nonwins']+=1
 maxS,B,co=caps(N,rs,F(row['upper']));assert maxS<=row['maxS'] and B<=F(row['scaled_kinetic_excess_upper'])
 if row['earlier_upper']is not None:
  oldS,oldB,oldco=caps(N,rs,F(row['earlier_upper']));assert oldS<=row['prior_maxS']
 else:oldco=None
 for rr in row['charge']:
  m=tuple(rr['m']);bb=co[m];assert bb[0]<=F(rr['upper'])and bb[1]<=F(rr['kinetic'])and bb[2]<=F(rr['fourier'])
  if oldco:
   assert oldco[m][0]<=F(rr['old']) and F(rr['upper'])<=F(rr['old']);seen['oldcaps']+=1;seen['strict']+=F(rr['upper'])<F(rr['old'])
  seen['charge']+=1
 print('INDEPENDENT PLANAR Ewald/HF/spin/charge PASS',row['id'],'upper',row['upper'],'HF gain',row['HF_gain'],'S',maxS,flush=True);seen['cases']+=1
print(dict(seen))
