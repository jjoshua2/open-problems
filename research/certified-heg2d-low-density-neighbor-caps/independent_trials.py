from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import isqrt,comb
from functools import lru_cache
import json,sys,base64,gzip
R=json.loads(gzip.decompress(base64.b64decode(sys.argv[1])))
# proof exact rational pi and sqrt bounds given independent directed Ewald above
def at(x,M):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(M));t=s+(-1)**M*x**(2*M+1)/F(2*M+1);return min(s,t),max(s,t)
a,b=at(F(1,5),32);c,d=at(F(1,239),16);pl=16*a-4*d;ph=16*b-4*c
def ss(x,D=10**18):
 k=isqrt((x*D*D).numerator//(x*D*D).denominator);return F(k,D),F(k+1,D)
def ceil(x,D=10**24):return F(-((-x*D).numerator//(-x*D).denominator),D)
def floor(x,D=10**24):return F((x*D).numerator//(x*D).denominator,D)
def area(g):return (F(1),F(1))if g=='square'else tuple(x/2 for x in ss(F(3)))
def Q(g,i,j,rec=False):return F(i*i+j*j) if g=='square' else (F(4,3)*(i*i-i*j+j*j)if rec else F(i*i+i*j+j*j))
M={'square':F('-1.10024442047'),'triangular':F('-1.106102586715')}
@lru_cache(None)
def LP(g,p):
 lim=110;areaL,areaH=area(g);a2=pl/areaH
 # direct radius lower computed using exact a² times metric, not product of separate root estimates
 cnt=Counter(Q(g,i,j) for i,j in product(range(-lim,lim+1),repeat=2)if i or j)
 main=sum(n*ceil(1/ss(a2*z)[0]**p)for z,n in cnt.items())
 fac=ss(a2*(F(1) if g=='square'else F(3,4)))[0]
 return main+F(8,(p-2)*lim**(p-2))/fac**p
@lru_cache(None)
def trial(g,N,r,p,b):
 alo=ss(pl/area(g)[1])[0];assert 2*b<alo
 m=[F(1)]
 for k in range(1,13):m.append(m[-1]*k/F(2*p+k+1))
 coef=F(1);corr=F(0)
 for k in range(1,13):
  coef*=F((2*k-1)**2,(2*k)**2)
  md=sum(comb(k,j)**2*m[j]*m[k-j]for j in range(k+1))
  factor=F(1)if N is None else 1-F(1,N**k)/ss(F(N))[1]
  corr+=coef*md*LP(g,2*k+1)*b**(2*k)*factor/2
 q=(2*b/alo)**2
 corr+=coef*md*LP(g,25)*b**24*q/(2*(1-q))
 return M[g]+F(p*(2*p+1),2*p-1)/(r*b*b)+corr
@lru_cache(None)
def hf(g,N,nu,nd):
 al,ah=area(g);Llo=ss(pl*N/ah)[0]
 vals=sorted((Q(g,i,j,True),(i,j))for i,j in product(range(-25,26),repeat=2))
 assert vals[max(nu,nd)-1][0]<26**2
 sh=sum(v[0]for v in vals[:nu])+sum(v[0]for v in vals[:nd])
 kl=2*pl*al*sh/N**2;kh=2*ph*ah*sh/N**2
 ex=F(0)
 for n in [nu,nd]:
  cnt=Counter(Q(g,i-k,j-l,True)for (_, (i,j)),(_, (k,l)) in combinations(vals[:n],2))
  ex+=sum(F(k)/ss(z)[1]for z,k in cnt.items())
 C=-M[g]/ss(F(N))[1]+Llo*ex/(ph*N*N)
 return kl,kh,C
A=json.loads(sys.argv[2])
n=0;w=0;cs=0
for x in R['finite']:
 j=x['id'];g=x['g'];N=x['N'];p=j.split('_');nu=int(p[-3]);nd=int(p[-2]);r=F(x['rs'])
 kl,kh,ch=hf(g,N,nu,nd)
 assert ch>=F(x['cHF']) and kh/r**2-ch/r<=F(x['HF_upper'])
 Uscaled=kh-r*ch;C=ch
 if x['trial'] is not None:
  n+=1;t=x['trial'];u=trial(g,N,r,t['p'],F(t['b']))
  assert u/r<=F(t['U'])
  C=max(C,kl/r-u);Uscaled=min(Uscaled,r*u)
  w+=int(u/r<kh/r**2-ch/r)
 for aid,L in A:
  if aid.rsplit('_',1)[0]!=j.rsplit('_',1)[0]:continue
  z=F(aid.rsplit('_',1)[1])
  if 0<z<r:C=max(C,(F(L)*z*z-Uscaled)/(r-z))
 assert C>=F(x['c'])
 cs+=1
print("independent tighter exact all",cs,"HF/anchor slopes, all",n,"compatible upper trials dominate stored bounds; HF wins at least",w)
for x in R['tdl']:
 r=F(x['rs']);t=x['trial'];u=trial('triangular',None,r,t['p'],F(t['b']))
 k0=F(1,2)if x['pol']==0 else F(1)
 ch=4*(ss(F(2))[0]if x['pol']==0 else 2)/(3*ph)
 assert u/r<=F(t['U']) and max(ch,k0/r-u)>=F(x['c'])
print("independent tighter exact all18 TDL upper and slope checks PASS")
