from fractions import Fraction as F
from pathlib import Path
import json
m=json.load(open('moments.json'));p=json.load(open('psd.json'));assert p['entries']==1110210 and p['weighted']==27 and p['direct']==12
Q=10**15
def fval(i):
 e=(i>>23)&255;frac=i&((1<<23)-1)
 if e==0:return F(frac,2**149)
 z=(1<<23)+frac;k=e-127-23
 return F(z*2**k) if k>=0 else F(z,2**(-k))
def fp32(x):
 if x==0:return 0
 a=abs(x);lo=0;hi=0x7f7fffff
 while hi-lo>1:
  mid=(lo+hi)//2
  if fval(mid)<=a:lo=mid
  else:hi=mid
 if a>=fval(hi):j=hi
 else:
  d0=a-fval(lo);d1=fval(hi)-a
  j=lo if d0<d1 or d0==d1 and lo%2==0 else hi
 return j|(0x80000000 if x<0 else 0)
def ticks(l,u):return l.numerator*Q//l.denominator,-((-u.numerator*Q)//u.denominator)
def interval(l,u):
 a,b=ticks(l,u);lc,uc=F(a,Q),F(b,Q);assert lc<=l<=u<=uc
 bins=[fp32(l),fp32(u),fp32(lc),fp32(uc)]
 return dict(L=str(l),U=str(u),ticks=[a,b],width=str(F(b-a,Q)),rawWidth=str(u-l),fp32=[hex(x) for x in bins],unique=len(set(bins))==1)
out={};ranges={}
for v,pole,prior in zip(m,[F(-8999,1000),F(-8978,1000)],[(F('-9.626'),F('-9.615272027316')),(F('-8.999'),F('-8.988889042884'))]):
 N,H,H2=map(int,[v['N'],v['H'],v['H2']]);mu=F(H,80*N);var=F(N*H2-H*H,80*80*N*N);assert var>=0 and mu<pole
 l=max(prior[0],mu-var/(pole-mu));u=min(prior[1],mu);assert l<=u
 r=interval(l,u);a,b=r['ticks'];ratio=1-F(b-a,Q)/(prior[1]-prior[0]);r.update(mu=str(mu),variance=str(var),pole=str(pole),closure=str(ratio),secondary=ratio>=F(99,100) and u-l<prior[1]-prior[0] and F(b-a,Q)<prior[1]-prior[0])
 out[v['label']]=r;ranges[v['label']]=(l,u)
la,ua=ranges['A'];lt,ut=ranges['T'];out['gap']=interval(lt-ua,ut-la)
out['nextDistinctSeparation']=str(F(-8978,1000)-ut)
wa,wt,wg=[F(out[k]['width']) for k in ('A','T','gap')]
out['primary']=wa<=F(1,10**7) and wt<=F(1,10**7) and wg<=F(2,10**7)
out['stretch']=wa<=F(1,10**12) and wt<=F(1,10**12)
for k,(l,u) in ranges.items():
 out[k]['rawPauliTotal']=interval(4*l,4*u);out[k]['physicalPerSite']=interval(l/16,u/16)
Path('score.json').write_text(json.dumps(out,indent=2)+'\n')
for k in ('A','T','gap'):print(k,out[k]['ticks'],out[k]['width'],out[k]['fp32'],out[k]['unique'])
print('primary',out['primary'],'stretch',out['stretch'])
