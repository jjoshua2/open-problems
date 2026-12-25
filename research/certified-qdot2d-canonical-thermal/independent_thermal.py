from fractions import Fraction as F
from itertools import product
from math import comb,isqrt,factorial,ceil as mceil
from functools import lru_cache
from collections import defaultdict
import sys,json
A=json.loads(sys.argv[1]);R=json.loads(sys.argv[2]);targets={x['id']:x for x in A['targets']};aux=A['auxiliary'];Q=10**30
def floor(x,D=Q):return F((x*D).numerator//(x*D).denominator,D)
def ceil(x,D=Q):return -floor(-x,D)
orb=[e for e in range(1,80)for _ in range(e)]
def shell(n):return sum(orb[:n])
def mu(n):return orb[n-1]if n else 0
# Alternate shifted grand polynomial near Fermi shell, holes and particles with exact count matching.
@lru_cache(None)
def shifted(n,R):
 if n==0:return (1,)+(0,)*R
 m=mu(n);p=n-m*(m-1)//2;dp={(0,0):1}
 # each (delta count, excitation) polynomial over holes below, arbitrary current shell, particles above
 for e in range(1,m):
  cost=m-e;out=defaultdict(int)
  for (d,r),v in dp.items():
   for h in range(min(e,(R-r)//cost)+1):out[d-h,r+h*cost]+=v*comb(e,h)
  dp=out
 out=defaultdict(int)
 for (d,r),v in dp.items():
  for j in range(m+1):out[d+j-p,r]+=v*comb(m,j)
 dp=out
 for cost in range(1,R+1):
  e=m+cost;out=defaultdict(int)
  for(d,r),v in dp.items():
   for j in range(min(e,(R-r)//cost)+1):out[d+j,r+j*cost]+=v*comb(e,j)
  dp=out
 return tuple(dp.get((0,r),0)for r in range(R+1))
@lru_cache(None)
def cnt(a,b,R):
 x,y=shifted(a,R),shifted(b,R)
 F0=[sum(x[j]*y[r-j]for j in range(r+1))for r in range(R+1)]
 B=[F0[r]-(2*F0[r-1]if r else 0)+(F0[r-2]if r>=2 else 0) for r in range(R+1)]
 assert all(0<=v<=w for v,w in zip(B,F0))
 # exact independent COM convolution inversion all terms
 assert all(sum((j+1)*B[r-j]for j in range(r+1))==F0[r]for r in range(R+1))
 return B
def cap(n):
 return 1 if n==0 else 2**mu(n)*3**(2*mu(n)+2)
def trace(a,b,k,q,R):
 bs=cnt(a,b,R);return ceil(sum(v*q**(r-k)for r,v in enumerate(bs)if r>=k)+2**k*cap(a)*cap(b)*(2*q)**(R+1-k))
@lru_cache(None)
def exp(x):
 assert x>=0
 if not x:return F(1),F(1)
 z=x;n=0
 while z>F(1,8):z/=2;n+=1
 terms=[z**i/factorial(i)for i in range(41)]
 l=sum(terms);h=l+2*terms[-1]*z/41
 lo=floor(1/h);hi=ceil(1/l)
 for _ in range(n):lo=floor(lo*lo);hi=ceil(hi*hi)
 return lo,hi
def lnupper(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def l(t):
  y=(t-1)/(t+1)
  return 2*sum(y**(2*i+1)/F(2*i+1)for i in range(64))+2*y**129/(129*(1-y*y))
 return ceil(l(x)+k*l(F(2)))
def cbrt(x,D=10**12):
 v=(x*D**3).numerator//(x*D**3).denominator
 a=0;b=1
 while b**3<=v:b*=2
 while b-a>1:
  m=(a+b)//2
  if m**3<=v:a=m
  else:b=m
 return F(a,D)
@lru_cache(None)
def offs(N,w):
 P=N*(N-1)//2
 return [(F(3,2)*cbrt((1-F(j,1000)**2)*w*w*F(P**3,N)),F(j,1000))for j in range(1,1000)]
@lru_cache(None)
def best(N,w,m):return max((d+j*w*m,j)for d,j in offs(N,w))
tested_prob=0;screen=0
for p in R['prob']:
 d=targets[p['id']];N,a,b=d['n'],d['a'],d['b'];w=F(d['w']);U=F(d['u'])
 possible=[]
 for s,alpha,g in p['screened_spin']:
  aa=(N+s)//2;bb=N-aa;m=shell(aa)+shell(bb)-1;flr,alf=best(N,w,m)
  assert F(alpha)==alf and F(g)==flr-(U-w);screen+=1
  if flr>U-w:possible.append(s)
 angular=(N,a,b)in[(3,2,1),(6,3,3)]
 af,al=best(N,w,shell(a)+shell(b))if angular else (F(0),F(0))
 assert len(p['probabilities'])==int(bool(possible))+int(angular and af>U-w)
 for q in p['probabilities']:
  typ=q['kind'];s=q['S2_ge']
  if typ=='spin':
   assert s==min(possible);aa=(N+s)//2;bb=N-aa;k=0
  else:aa=a;bb=b;k=1
  flr,alpha=best(N,w,shell(aa)+shell(bb)-1+k);g=flr-(U-w)
  assert F(q['alpha'])==alpha and F(q['floor_relative'])==flr and F(q['gap'])==g and g>0
  for z in q['rows']:
   Z=z['betaomega'];beta=F(Z,w);ehi=exp(beta*g)[1];tq=exp(F(Z)*alpha)[1];assert tq<F(1,2)
   B=trace(aa,bb,k,tq,z['tail_R'])
   m=min(F(1),ehi*B)
   total=min(F(1),m+2*exp(F(Z))[1])if k else m
   assert m<=F(z['relative_bound']) and total<=F(z['total_bound'])
   assert z['strict']==(F(z['total_bound'])<1)
   tested_prob+=1
print("independent exact shifted Fermi-shell coefficient and tighter directed exponential:",screen,"spin screens",tested_prob,"probability rows PASS")
# explicit tail analytic cap test normalized at q0=.5 finite partial sums≤cap; counts full infinite via proof
for n in [0,1,2,3,4,5,6,9,20,30]:
 R0=65 if n>=20 else 40
 z=shifted(n,R0);assert sum(F(v,2**r)for r,v in enumerate(z))<=cap(n)
print("shifted q=.5 cap finite prefixes and exact COM convolution controls PASS")
# independent selected energy secant and COM interval; exact alternate physical algebra output verification
def sqrtlo(x,D=10**12):return F(isqrt((x*D*D).numerator//(x*D*D).denominator),D)
thermal={(x['id'],x['betaomega']):x for x in R['thermal']}
ids=['harmonic_3_O_2_1_w4','harmonic_6_O_3_3_w100','harmonic_6_O_3_3_w0.01','harmonic_40_O_20_20_w1','harmonic_60_O_30_30_w1']
nonwins=[]
for d in A['targets']:
 if d['id'].split('/')[1]not in ids:continue
 N,a,b=d['n'],d['a'],d['b'];w,L,U=map(F,[d['w'],d['l'],d['u']]);A0=shell(a)+shell(b)-1
 flr,alpha=best(N,w,A0);P=N*(N-1)//2;B=F(P**3,N)/w
 for z in [8,16,32,64]:
  candidates=[]
  for zp in [1,2,3,4,6,8,12,16,24,32]:
   if zp>=z:continue
   qlo,qhi=exp(F(zp)*alpha)
   if qhi>=F(1,4):continue
   RR=40 if N<=10 else 65
   norm=trace(a,b,0,qhi,RR)
   # multiply numerator by w to avoid β fractions
   E=(F(z)*(U-w)-zp*flr+w*lnupper(max(F(1),norm)))/(z-zp)
   candidates.append((E,zp,norm,RR))
  if not candidates:
   assert (d['id'],z)not in thermal
   # nonwin algorithm criterion, tighter q screen also fails
   nonwins.append((d['id'],z));continue
  r=thermal[d['id'],z];Er=F(r['relative_energy_upper'])
  assert F(r['alpha'])==alpha and F(r['relative_trace_floor'])==flr
  matching=[x for x in candidates if x[1]==r['secant_betaomega']];assert matching and matching[0][0]<=Er and matching[0][2]<=F(r['norm_trace_upper'])
  assert matching[0][3]==r['tail_R']
  l=(L-w)/w;u=Er/w
  def fail(y):return 3*y*y-2*l*y-A0*A0<0 or (y*y-A0*A0)**2<B*y
  lo=max(F(A0),2*l/3);hi=u;x,t=lo,hi;assert not fail(hi)
  for _ in range(60):
   m=(x+t)/2
   if fail(m):x=m
   else:t=m
  lo=max(lo,x)
  for _ in range(100):
   h=u-sqrtlo(B/hi)/2
   if h>=hi:break
   hi=h
  assert hi>=u/3 and 4*hi*(u-hi)**2<=B
  local=(lo,hi);wl=wh=None
  for e in aux:
   if e['id'].rsplit('_w')[0]!=d['id'].rsplit('_w')[0]:continue
   wp=F(e['id'].rsplit('_w')[-1]);Lp=F(e['l'])
   for i in range(5,1201):
    s=F(i,200);C=2/s-1/s**2;Z=F(3,2)*w*w/s**2+wp*wp*s*s/2-2*w*w/s
    if not Z:continue
    yy=w*(Lp-wp-C*(Er if C>=0 else L-w))/Z
    if Z>0 and yy>lo:lo=yy;wl=[e['id'],str(s),str(yy)]
    if Z<0 and yy<hi:hi=yy;wh=[e['id'],str(s),str(yy)]
  assert wl==r['transfer_lo'] and wh==r['transfer_hi'] and lo<=hi
  c0=max(sqrtlo(B/hi),2*(l-hi));c1=min(2*(u-lo),hi-F(A0*A0)/hi)
  qlo,qhi=exp(F(z));COM=( (1+qlo)/(1-qlo),(1+qhi)/(1-qhi))
  cl,ch=map(F,r['COM_y']);assert cl<=COM[0]<=COM[1]<=ch
  rad=[floor((lo+cl)/(N*w),10**10),ceil((hi+ch)/(N*w),10**10)]
  C=[floor(c0*w,10**10),ceil(c1*w,10**10)];cf=[floor(c0/(u+ch),10**10),ceil(c1/(l+cl),10**10)]
  assert rad==list(map(F,r['rad2'])) and C==list(map(F,r['C'])) and cf==list(map(F,r['C_fraction']))
  assert F(r['local_radius2_width'])==(local[1]-local[0]+ch-cl)/(N*w) and F(r['final_radius2_width'])==(hi-lo+ch-cl)/(N*w)
  print("thermal row",d['id'],z,"directed secant and exact radius/dilation PASS")
print("thermal nonwins",nonwins)
assert len(nonwins)==1 and len(thermal)==19
for j in R['joint']:
 p=next(x for x in R['prob']if x['id']==j['id']);z=j['betaomega']
 vals=[F(next(x for x in q['rows']if x['betaomega']==z)['total_bound'])for q in p['probabilities']]
 assert max(F(0),floor(1-sum(vals),10**10))==F(j['desired_spin_and_angular_weight_lower'])
for c in R['large_cloud_comparison']:
 z=c['betaomega'];a=thermal['QDot2D/harmonic_40_O_20_20_w1',z];b=thermal['QDot2D/harmonic_60_O_30_30_w1',z];g=F(b['rad2'][0])-F(a['rad2'][1]);assert g==F(c['N60_minus_N40_rad2_lower'])and (g>0)==c['strict']
print("PASS all spin/angular probabilities, joint union, large-cloud comparisons and thermal rows")
