from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,isqrt
from pathlib import Path
import json,hashlib
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),24);c,d=at(F(1,239),12);pl,ph=16*a-4*d,16*b-4*c
def cb(x,S=10**9):
 l,h=0,1
 while F(h,S)**3<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,S)**3<=x:l=m
  else:h=m
 return F(l,S),F(h,S)
def upp(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**12):return F(x.numerator*S//x.denominator,S)
# For finite shells rational exp upper (coarse rational evaluation to reduce huge arithmetic)
assert sum((pl/4)**i/factorial(i)for i in range(10))>2
def ee(z):
 x=low(pl*z,10**8)
 return upp(1/sum(x**i/factorial(i)for i in range(32)),10**30)
# real cutoff k in [-8,8]^3, k=2R all same parity; reciprocal n integer even sum [-4,4]
from collections import Counter
real=Counter(sum(i*i for i in k)for k in product(range(-8,9),repeat=3) if any(k) and k[0]%2==k[1]%2==k[2]%2)
rec=Counter(sum(i*i for i in k)for k in product(range(-4,5),repeat=3) if any(k) and sum(k)%2==0)
def rt(s):
 z=F(s,4)
 base=ee(z)/(2*pl*z)*(1-F(1,2)/ph/z+F(3,4)/pl**2/z**2)
 if s<=16:
  # alternating Taylor partial ending negative, all subsequent term magnitude decreasing
  n=81;assert ph*z<n
  ser=sum((-1)**k*(ph if k%2 else pl)**k*z**k/(factorial(k)*(2*k+1))for k in range(n+1-1))
  assert (n-1)%2==0 # use one extra negative term
  ser-= (ph*z)**n/(factorial(n)*(2*n+1))
  S=10**15;l=isqrt(z.numerator*S*S//z.denominator)
  return min(base,F(S,l)/2-ser)
 return base
def gt(s):return ee(F(s))/(pl*s)
# tail using k max>=9, exp(-πk²/4)<2^-k², remaining scalar rational prefactors <2
q=F(1,2)
tail=2*6*q**81/(1-q**19)*(1+2*q/(1-q**3))**2
M=-2+sum(n*rt(s)for s,n in real.items())+sum(n*gt(s)for s,n in rec.items())+2*tail
assert M<0
alo,ahi=cb(8*pl/3)[0],cb(8*ph/3)[1]
mad=upp(M/ahi);assert mad<-F(89,100)
print('BCC Madelung upper',mad,float(mad),'a bounds',alo,ahi)
# Independent primitive reciprocal lattice and finite tiling exact distances (integer doubled coordinates).
for m in (1,2,3,4):
 P={tuple(2*i+s for i in x)for x in product(range(m),repeat=3)for s in (0,1)}
 assert len(P)==2*m**3
 R={(i,j,k)for i,j,k in product(range(2*m),repeat=3)if i%2==j%2==k%2}
 assert P==R
 assert all((sum(min(abs(a-b),2*m-abs(a-b))**2 for a,b in zip(x,y))>=3)for x,y in combinations(P,2))
# Universal nval lower per scaled electron: finite reference kinetic from exact shell counts;
# upper energy prior HF: Kfill exact (cancel) − c/r. Using audited predecessor c≥.9−slack/r.
def kfill_hi(N):
 Llo=cb(4*pl*N/3)[0]
 modes=sorted(sum(i*i for i in x)for x in product(range(-8,9),repeat=3))
 assert modes[N//2]<81 and modes[N//2]>modes[N//2-1]
 return upp(4*ph**2*sum(modes[:N//2])/(N*Llo**2))
def kfill(N):
 Lhi=cb(4*ph*N/3)[1]
 modes=sorted(sum(i*i for i in x)for x in product(range(-8,9),repeat=3))
 assert modes[N//2]<81 and modes[N//2]>modes[N//2-1]
 return low(4*pl**2*sum(modes[:N//2])/(N*Lhi**2))
def bcc_upper(r,N=None):
 # b/r grid exact, b<=sqrt3*a_conv/4 (strict disjoint balls).
 fit=[]
 for p in range(1,11):
  # exact beta integral via polynomial expansion independently verifies K and <x²>.
  from math import comb
  norm=sum(F((-1)**j*comb(2*p,j),2*j+3)for j in range(2*p+1))
  kin=2*p*p*sum(F((-1)**j*comb(2*p-2,j),2*j+5)for j in range(2*p-1))/norm
  mom=sum(F((-1)**j*comb(2*p,j),2*j+5)for j in range(2*p+1))/norm
  assert kin==F(3*p*(4*p+3),4*(2*p-1)) and mom==F(3,4*p+5)
  for i in range(20,100):
   z=F(i,100)
   if 16*z*z>=3*alo*alo:continue
   U=mad+kin/(r*z*z)+(1-(F(1,N)if N else 0))*z*z*mom/2
   fit.append((U,z,p))
 return min(fit)
def D(a,b,w):
 y=b/a
 assert 0<y<2
 pbb=F(6,5)-y*y/2+3*y**3/16-y**5/160
 pss=1-y/4
 t=abs(1-y)
 pbs=(F(3,4)*(1-t*t)-F(1,8)*(1-t**4)+y)/(2*y)
 v=(1/y-w*w*pbb-2*w*(1-w)*pbs-(1-w)**2*pss)/a
 assert v>0
 return v
def cost(a,w):return (F(1,2)+w*w/10)/a+(F(1,2)-w/5)*a*a
bs=[F(i,100)for i in (10,25,40,50,60,75,100)]
# Select fixed small grid, optimize exact rationals, no FP comparisons.
grid=[]
for b in bs:
 a=[]
 for j in range(60,201):
  for w in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
   r=F(j,100)
   if b>=2*r:continue
   a.append((r,w,cost(r,w),D(r,b,w)))
 grid.append((b,a))
def caps(c):
 res=[]
 for b,G in grid:
  # N^-1 unordered pair count factor 2 in mean ordered number of neighbors.
  base=2*(F(9,10)-c)/D(F(1),b,F(1))
  v,a,w=min((2*(k-c)/d,a,w)for a,w,k,d in G)
  assert v<=base and v>=0
  res.append(dict(b=str(b),baseline=str(upp(base)),cap=str(upp(v)),a=str(a),w=str(w),close_fraction=str(min(1,upp(v)))))
 return res
P=Path('qmbl_heg_charge_constraints')
anchors=[["HEG3D/sc_114_P_57_57_0.5","1648751/500000"],["HEG3D/sc_114_P_57_57_1","257957/500000"],["HEG3D/sc_114_P_57_57_10","-69863/1000000"],["HEG3D/sc_114_P_57_57_2","-29793/500000"],["HEG3D/sc_114_P_57_57_20","-97837/2500000"],["HEG3D/sc_114_P_57_57_5","-54099/500000"],["HEG3D/sc_14_P_7_7_0.1","106037579/1000000"],["HEG3D/sc_14_P_7_7_0.2","24995967/1000000"],["HEG3D/sc_14_P_7_7_0.3","2609171/250000"],["HEG3D/sc_14_P_7_7_0.4","2746139/500000"],["HEG3D/sc_14_P_7_7_0.5","3272909/1000000"],["HEG3D/sc_14_P_7_7_0.6","420939/200000"],["HEG3D/sc_14_P_7_7_0.7","1422761/1000000"],["HEG3D/sc_14_P_7_7_0.8","993689/1000000"],["HEG3D/sc_14_P_7_7_0.9","88441/125000"],["HEG3D/sc_14_P_7_7_1","507549/1000000"],["HEG3D/sc_14_P_7_7_10","-69127/1000000"],["HEG3D/sc_14_P_7_7_100","-841093/100000000"],["HEG3D/sc_14_P_7_7_15","-807939/16250000"],["HEG3D/sc_14_P_7_7_2","-57429/1000000"],["HEG3D/sc_14_P_7_7_20","-2513099/65000000"],["HEG3D/sc_14_P_7_7_3","-113543/1000000"],["HEG3D/sc_14_P_7_7_30","-2602381/97500000"],["HEG3D/sc_14_P_7_7_4","-28709/250000"],["HEG3D/sc_14_P_7_7_40","-2042181/100000000"],["HEG3D/sc_14_P_7_7_5","-21313/200000"],["HEG3D/sc_14_P_7_7_50","-329287/20000000"],["HEG3D/sc_14_P_7_7_6","-48629/500000"],["HEG3D/sc_14_P_7_7_60","-69017/5000000"],["HEG3D/sc_14_P_7_7_7","-44349/500000"],["HEG3D/sc_14_P_7_7_70","-1188941/100000000"],["HEG3D/sc_14_P_7_7_8","-16241/200000"],["HEG3D/sc_14_P_7_7_80","-104457/10000000"],["HEG3D/sc_14_P_7_7_9","-74727/1000000"],["HEG3D/sc_14_P_7_7_90","-931739/100000000"],["HEG3D/sc_162_P_81_81_1","47843/100000"],["HEG3D/sc_162_P_81_81_10","-1096/15625"],["HEG3D/sc_162_P_81_81_20","-783377/20000000"],["HEG3D/sc_162_P_81_81_5","-109041/1000000"],["HEG3D/sc_246_P_123_123_1","101777/200000"],["HEG3D/sc_246_P_123_123_10","-69913/1000000"],["HEG3D/sc_246_P_123_123_20","-3912259/100000000"],["HEG3D/sc_246_P_123_123_5","-108317/1000000"],["HEG3D/sc_54_P_27_27_0.5","3059621/1000000"],["HEG3D/sc_54_P_27_27_1","229691/500000"],["HEG3D/sc_54_P_27_27_10","-37891/544000"],["HEG3D/sc_54_P_27_27_100","-837541/100000000"],["HEG3D/sc_54_P_27_27_15","-1016381/20400000"],["HEG3D/sc_54_P_27_27_2","-34993/500000"],["HEG3D/sc_54_P_27_27_20","-525467/13600000"],["HEG3D/sc_54_P_27_27_3","-119381/1000000"],["HEG3D/sc_54_P_27_27_4","-14783/125000"],["HEG3D/sc_54_P_27_27_5","-108973/1000000"],["HEG3D/sc_54_P_27_27_50","-327391/20000000"],["HEG3D/sc_54_P_27_27_7.5","-17219/200000"],["HEG3D/sc_66_P_33_33_1","486019/1000000"],["HEG3D/sc_66_P_33_33_10","-69827/1000000"],["HEG3D/sc_66_P_33_33_2","-63939/1000000"],["HEG3D/sc_66_P_33_33_20","-1959731/50000000"],["HEG3D/sc_66_P_33_33_5","-108373/1000000"]]
rows=[]
prior=json.load(open(P/'finite_results.json'))
src={x['id']:x for x in json.load(open(P/'finite_source_manifest.json'))}
for x in prior['uniform']:
 r=F(x['rs']);N=x['N']
 if r<10:continue
 s=src[x['id']];raw=(P/'finite_source'/s['file']).read_bytes()
 a=json.loads(raw,parse_float=F);assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==s['sha']==x['sha']==s['current']
 assert a['n_sites']==N and a['instance_id']==x['id'] and a['boundary']=='P' and a['lattice']=='sc' and a['params']['twist']=='Gamma' and a['params']['N_up']==a['params']['N_dn']==N//2
 c=F(9,10)-F(x['deltaT_scaled_upper'])/r
 assert c>0
 old=caps(c)
 Uscaled=kfill_hi(N)-r*c
 u,z,power=None,None,None
 if N==54:
  u,z,power=bcc_upper(r,N)
  c=max(c,kfill(N)/r-u)
  Uscaled=min(Uscaled,r*u)
 direct=c
 for aid,L in anchors:
  if aid.rsplit('_',1)[0]!=x['id'].rsplit('_',1)[0]:continue
  t=F(aid.rsplit('_',1)[1])
  if 0<t<r:c=max(c,(F(L)*t*t-Uscaled)/(r-t))
 print(x['id'],'c',float(c),'BCC U*r',None if u is None else float(u),'near .5',float(F(caps(c)[3]['cap'])))
 rows.append(dict(id=x['id'],sha=x['sha'],N=N,rs=str(r),upper_scaled_r=None if u is None else str(upp(u)),radius=None if z is None else str(z),power=power,c=str(c),direct=str(direct),old=old,caps=caps(c)))
# TDL compare certified r=1 transferred upper .61619−T0*(1−r)/r etc -> c=T0−.61619
Tlo=F(3,10)*cb(9*pl/4)[0]**2
assert Tlo-F(61619,100000)>F(48,100)
tdl=[]
for r in map(F,(10,15,20,30,40,50,75,100,150,200)):
 c=Tlo-F(61619,100000)
 u,z,power=bcc_upper(r)
 cn=max(c,Tlo/r-u)
 direct=cn
 T_hi=F(3,10)*cb(9*ph/4)[1]**2
 Uscaled=min(T_hi-r*c,r*u)
 cn=max(cn,(F(50115,100000)-Uscaled)/(r-1))
 print('TDL',r,'c',float(cn),'U*r',float(u),'near .5',float(F(caps(cn)[3]['cap'])))
 tdl.append(dict(rs=str(r),direct=str(direct),c=str(cn),bcc_upper_scaled_r=str(upp(u)),radius=str(z),power=power,old=caps(c),caps=caps(cn)))
print('rows',len(rows),'TDL',len(tdl),'exact claims PASS')
import gzip,base64
z=gzip.compress((json.dumps(dict(mad=str(mad),rows=rows,tdl=tdl),separators=(',',':'))+'\n').encode(),mtime=0)
print('RESULTGZIP',hashlib.sha256(z).hexdigest(),base64.b64encode(z).decode())
