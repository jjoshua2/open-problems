from intervals import *
from itertools import product,combinations
from functools import lru_cache
from math import comb
from collections import Counter
from pathlib import Path
import plaque_primitives as pp
import sympy as S
import hashlib,json
SRC={"1_1":"d4966b37d007ee2072dc81d6bea695d86b4df2df","1_2":"305d72c1ab87cf456bbbe9f2e4f2a1ba2e31c5e4","1_4":"f37e472ec3710b7a0df4db5289dcd733d1a6eaed","2_1":"2919bbe903a11aeb476472fb01b064872364beb3","2_2":"e2c4d7e68908aeef8d2e51fa43793d8177e270d7","2_4":"fa442f26db8767646d0b715b2135086c819e6bff"}
for key,h in SRC.items():
 d,v=map(int,key.split('_'));raw=Path(f'source_{key}.json').read_bytes();check(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==h)
 src=json.loads(raw,parse_float=F);N=32 if d==1 else 64;name='chain' if d==1 else 'square'
 check(src['params']=={'Nf':N//2,'V':v}and src['boundary']=='P' and src['n_sites']==N and src['instance_id']==f'tV/{name}_{N}_P_{N//2}_{v}')
MU={(1,1):['.8673','.9843','.9981'],(1,2):['1.4082','1.9388','1.9924'],(1,4):['1.6532','3.7901','3.9721'],(2,1):['1.3857','1.9084','1.9871'],(2,2):['1.6471','3.6912','3.9597'],(2,4):['1.6692','7.1168','7.9203']}
L={1:{0:F(-317286574613,500000000000),1:F(-9449,16800),2:F(-7801,16800),4:F(-667,2100)},2:{0:F(-791053391,10**9),1:F(-51507572943109,10**14),2:F(-91807,300000),4:F(-849311,4800000),8:F(-326717,2880000)}}
U={1:{1:F(-97244096431,200000000000),2:F(-343733149667,10**12),4:F(-203719291371,10**12)},2:{1:F(-46031047701,10**11),2:F(-145573223,500000000),4:F(-4003314469,25000000000)}}
def geom(d):return (32,1)if d==1 else (8,8)
def shapes(d):return [(2,1),(4,1),(8,1)]if d==1 else [(2,2),(4,2)]
def local(shape,scaled):
 a,b=shape;X=list(product(range(a),range(b)));E=[]
 for i,(x,y) in enumerate(X):
  for dx,dy,w in [(1,0,F(a,a-1)),(0,1,F(b,b-1)if b>1 else F(0))]:
   if (x+dx,y+dy)in X:E.append((i,X.index((x+dx,y+dy)),w if scaled else F(1)))
 return X,E
def edge(u,v):return tuple(sorted((u,v)))
def verify_cover(d,shape,omit=False):
 X,E=local(shape,True);a,b=shape;Lx,Ly=geom(d)
 whole=Counter(edge((x,y),((x+dx)%Lx,(y+dy)%Ly))for x,y in product(range(Lx),range(Ly))for dx,dy in ([(1,0)] if d==1 else[(1,0),(0,1)]))
 cnt=Counter()
 for ox,oy in product(range(a),range(b)):
  if omit and ox==oy==0:continue
  for tx,ty in product(range(0,Lx,a),range(0,Ly,b)):
   Y=[((x+tx+ox)%Lx,(y+ty+oy)%Ly)for x,y in X]
   for i,j,w in E:cnt[edge(Y[i],Y[j])]+=w/(a*b)
 return cnt==whole
for d in [1,2]:
 for sh in shapes(d):check(verify_cover(d,sh)and not verify_cover(d,sh,True))
check(exp(F(-1)).upper()<1 and exp(F(1)).lower()>1)
def correction_cdf(cdf):
 lo,hi=cdf;check(lo>0 and hi>=lo)
 return I.raw(I(pp.log_upper_lower(lo)[0]).l,I(pp.log_upper_lower(hi)[1]).u)
try:correction_cdf((F(0),F(0)))
except RuntimeError:pass
else:raise RuntimeError('zero denominator accepted')
@lru_cache(None)
def cosk(k,L):
 j=k%L;j=min(j,L-j);return cos(PI*F(2*j,L))
def coef(polys,maxn):
 z=[I(1)]+[I(0)]*maxn
 for P in polys:
  b=[I(0)]*(maxn+1)
  for i,a in enumerate(z):
   for j,c in enumerate(P[:maxn-i+1]):b[i+j]+=a*c
  z=b
 return z
@lru_cache(None)
def free(d,T,mu):
 a,b=geom(d);N=a*b;K=list(product(range(a),range(b)));E=[2*cosk(x,a)+(2*cosk(y,b)if d==2 else I(0))for x,y in K]
 Zfree=coef([[I(1),exp(e/T)]for e in E],N//2)[N//2];check(Zfree.l>0)
 A=[exp((e+mu)/T)for e in E];p=[v/(1+v)for v in A];check(all(0<x.l<=x.u<D for x in p))
 logZ=sum(log(1+v)for v in A)
 ps=coef([[I(1),q]for q in A],N//2)
 # Use unnormalised positive coefficient and exact rational ratios: tiny CDFs cannot round to zero.
 denom=I(1)
 for q in A:denom*=1+q
 tail=sum(ps);cdf=(tail.lower()/denom.upper(),tail.upper()/denom.lower());pk=ps[-1].upper()/denom.lower();check(cdf[0]>0 and cdf[1]>=cdf[0])
 e0=-T*log(Zfree)/N
 table={(i,j):sum(q*cosk(i*x,a)*cosk(j*y,b)for q,(x,y)in zip(p,K))/N for i,j in product(range(8),range(2))}
 return e0,logZ/N,table,cdf,pk
def det(A):
 B=[r[:]for r in A];n=len(B);p=1;sg=1
 for k in range(n-1):
  i=next((i for i in range(k,n)if B[i][k]),None)
  if i is None:return 0
  if i!=k:B[i],B[k]=B[k],B[i];sg=-sg
  q=B[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    z=B[i][j]*q-B[i][k]*B[k][j];check(z%p==0);B[i][j]=z//p
  p=q
 return sg*B[-1][-1]if n else 1
def patch(K,shape,V,T):
 check(V>=0 and T>0)
 X,E=local(shape,True);m=len(X);C=[[K[abs(x-a),abs(y-b)]for a,b in X]for x,y in X]
 mid=[[p.l+p.u for p in R]for R in C];delta=F(max(sum(p.u-p.l for p in R)for R in C),2*D)
 err=m*delta*(1+delta)**(m-1);sumprob=I(0);sumw=I(0)
 for s in range(1<<m):
  A=[[mid[i][j]if s>>i&1 else 2*D*(i==j)-mid[i][j]for j in range(m)]for i in range(m)]
  a=F(det(A),(2*D)**m);lo=max(F(0),a-err);hi=min(F(1),a+err);check(lo<=hi)
  p=I.raw(I(lo).l,I(hi).u);sumprob+=p
  u=sum(w for i,j,w in E if s>>i&1 and s>>j&1)
  check(u>=0);sumw+=p*exp(-F(V,T)*u)
 check(sumprob.l<=D<=sumprob.u and sumw.l>0)
 return sumw
try:patch({},(2,1),-1,1)
except RuntimeError:pass
else:raise RuntimeError('attraction accepted in repulsive cover')
@lru_cache(None)
def spectra(shape,V,scaled):
 X,E=local(shape,scaled);m=len(X);out=[]
 for n in range(m+1):
  bits=[sum(1<<i for i in c)for c in combinations(range(m),n)];idx={s:i for i,s in enumerate(bits)};A=S.zeros(len(bits))
  for i,s in enumerate(bits):
   A[i,i]=sum(S.Rational(V*w)*(int((s>>a)&1)-S.Rational(1,2))*(int((s>>b)&1)-S.Rational(1,2))for a,b,w in E)
   for a,b,w in E:
    if ((s>>a)^(s>>b))&1:
     if not s>>a&1:a,b=b,a
     q=pp.hop(s,a,b);check(q is not None);A[idx[q[0]],i]-=S.Rational(w)*q[1]
  check(A==A.T)
  roots=A.charpoly().as_poly().intervals(eps=S.Rational(1,10**12));check(sum(m for z,m in roots)==len(bits))
  out.append([(F(a),F(b),m)for (a,b),m in roots])
 return out
@lru_cache(None)
def localZ(shape,V,T,scaled):
 z=[]
 for es in spectra(shape,V,scaled):
  a=b=0
  for u,v,m in es:a+=m*pp.exp_fixed(-v/T)[0];b+=m*pp.exp_fixed(-u/T)[1]
  check(0<a<=b);z.append(I.raw(I(F(a,pp.S0)).l,I(F(b,pp.S0)).u))
 return z
def quantum(d,shape,V,T):
 a,b=geom(d);N=a*b;m=shape[0]*shape[1];tiles=N//m;check(N%m==0 and tiles%2==0)
 const=F(V*d,4);z=localZ(shape,V,T,True)
 lower=const-T*log(coef([z]*tiles,N//2)[N//2])/N
 z=localZ(shape,V,T,False)
 pair=sum(z[i]*z[m-i]for i in range(m+1));upper=const-T*log(pair)/(2*m)
 return lower,upper
RR=tuple(map(F,["1","9/8","5/4","3/2","7/4","2","5/2","3","4","5","6","8"]))
WW=tuple(map(F,["1/64","1/32","1/16","1/8","1/4","1/3","1/2","2/3","3/4","1","4/3","3/2","2"]))
@lru_cache(None)
def anchors(N):
 M=N//2;out=[]
 for r,w in product(RR,WW):
  q=r+1/r;z=sum(F(comb(M,k)*comb(M-k,k))*q**(M-2*k)*w**k for k in range(M//2+1))
  out.append((log(r).lower(),log(w).lower(),log(z).upper()/N))
 return out
def prior_matching(d,V,T):
 a,b=geom(d);N=a*b;gamma=F(1,2*d);ll=[(l,F(V-v))for v,l in L[d].items()]
 if d==2:ll.append((F(-4078499,3600000)+1,F(V-6)))
 Sdim=log(comb(N,N//2)).upper()/N;up=[(U[d][V]+T*Sdim,F(0))]
 for l,mu,A in anchors(N):
  den=1-T*gamma*l
  if den>0:up.append(((U[d][V]+T*A)/den,-T*gamma*(l*V+mu)/den))
 lo=F(0);hi=F(d,2)
 for a,b in ll:
  for c,e in up:
   f=b-e;g=c-a
   if f>0:hi=min(hi,g/f)
   elif f<0:lo=max(lo,g/f)
   else:check(g>=0)
 check(lo<=hi)
 C=[lo,hi]
 for (a,b),(c,e) in combinations(ll,2):
  if b!=e and lo<=(c-a)/(b-e)<=hi:C.append((c-a)/(b-e))
 res=L[d][V]-T*Sdim
 for l,mu,A in anchors(N):
  den=1-T*gamma*l
  if den<0:continue
  v=min(den*max(a+b*c for a,b in ll)+T*gamma*(l*V+mu)*c-T*A for c in C)
  res=max(res,v)
 return res
def floorgrid(x,m=10**9):z=F(x)*m;return F(z.numerator//z.denominator,m)
def ceilgrid(x,m=10**9):return -floorgrid(-x,m)
out=[]
for d,V in MU:
 for T,mu in zip([1,2,4],MU[d,V]):
  mu=F(mu);N=geom(d)[0]*geom(d)[1];e0,P,K,cdf,pk=free(d,T,mu)
  A=[];B=[];Q=[];W=[]
  for sh in shapes(d):
   k=sh[0]*sh[1];r=patch(K,sh,V,T);z=log(r)/k
   A.append(mu/2-T*(P+z));B.append(e0-T*z+T*correction_cdf(cdf)/N)
   q,w=quantum(d,sh,V,T);Q.append(q);W.append(w)
  old=max(prior_matching(d,V,T),e0.lower(),Q[0].lower(),A[0].lower())
  new=max(old,max(z.lower()for z in A+B+Q))
  upper=min(U[d][V],min(z.upper()for z in W))
  check(new<=upper)
  row=dict(d=d,V=V,T=T,mu=str(mu),shapes=shapes(d),GTcirc=[str(floorgrid(z.lower()))for z in A],GTcorrected=[str(floorgrid(z.lower()))for z in B],GC_upper_formula=[str(ceilgrid(z.upper()))for z in A],cdf_lower=str(cdf[0]),pk_upper=str(pk),quantum_lower=[str(floorgrid(z.lower()))for z in Q],paired_upper=[str(ceilgrid(z.upper()))for z in W],matching_lower=str(floorgrid(prior_matching(d,V,T))),free_lower=str(floorgrid(e0.lower())),old=str(floorgrid(old)),new=str(floorgrid(new)),upper=str(ceilgrid(upper)))
  out.append(row);print(row,flush=True)
Path('rows.json').write_text(json.dumps(out,indent=2)+'\n')
final=[]
for r in out:
 d,V,T=r['d'],r['V'],F(r['T']);old=F(r['old']);new=F(r['new'])
 for rr in out:
  t=F(rr['T'])
  if rr['d']!=d or rr['V']!=V or t<=T:continue
  a=T/t;old=max(old,(1-a)*L[d][V]+a*F(rr['old']));new=max(new,(1-a)*L[d][V]+a*F(rr['new']))
 check(old<=new<=F(r['upper']))
 z=dict(d=d,V=V,T=str(T),old=str(floorgrid(old)),new=str(floorgrid(new)),upper=r['upper'],gain=str(floorgrid(new)-floorgrid(old)),strict=floorgrid(new)>floorgrid(old));final.append(z);print('COMPOSITE',z,flush=True)
Path('combined.json').write_text(json.dumps(final,indent=2)+'\n')
