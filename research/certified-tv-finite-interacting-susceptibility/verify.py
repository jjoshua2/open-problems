from fractions import Fraction as F
from math import isqrt
import json,itertools
P=10**12
def read(p):return json.load(open(p))
def outlo(x):return F(x.numerator*P//x.denominator,P)
def outhi(x):return -outlo(-x)
def sqrtlo(x):return F(isqrt(x.numerator*P*P//x.denominator),P)
def chi_l(s,fu,T):
 # exact integer bisection floor of positive root T²x²+fu*x/4=s²
 lo,hi=0,int(s/T*P)+1
 while hi-lo>1:
  m=(lo+hi)//2
  x=F(m,P)
  if T*T*x*x+fu*x/4<=s*s:lo=m
  else:hi=m
 return F(lo,P)
kin={(x['d'],x['V'],F(x['T'])):tuple(map(F,x['K'])) for x in read('prior_intervals.json') if F(x['T'])>0}
pressure=read('prior_pressure.json')
eq={}
for x in pressure['high']:
 d,V,T,M=x['d'],x['V'],F(x['T']),x['mode']
 eq[d,V,T,M]=tuple(map(F,(x['M2']['lo'],x['M2']['hi'])))
low={}
for x in pressure['low']:
 T=F(x['T'])
 if not T:continue
 low[T]=x
 for m,a,b in [('Q',x['Q_L'],'1'),('stripe','0',x['stripe_U'])]:
  sa,sb=eq.get((2,4,T,m),(F(0),F(1)))
  eq[2,4,T,m]=(max(sa,F(a)),min(sb,F(b)))
keys=set(eq)
for d,V,T in kin:
 for mode in ['Q']+(['stripe'] if d==2 else []):keys.add((d,V,T,mode))
rows={}
for d,V,T,mode in sorted(keys):
 N=32 if d==1 else 64
 z=2*d; zp=z if mode=='Q' else 2
 # exact integer majorants of sqrt(zp*w4), sqrt(w4)
 w4=36 if zp==4 else 6
 a,b=(F(12),F(6)) if zp==4 else (F(7,2),F(5,2))
 assert a*a>=zp*w4 and b*b>=w4
 MU=8*a+2*z*V*(3*zp+b)
 ku={1:F(317286574613,500000000000),2:F(791053391,10**9)}[d]
 kl,ku=kin.get((d,V,T),(F(0),ku))
 if (d,V)==(2,4) and T in low:
  # E>= audited same-Hamiltonian V4 floor, while E<=U+T log(dim)/N
  # log 2 < .7 follows e^.7>1+.7+.7²/2+.7³/6>2.
  ku=min(ku,4*F(low[T]['C_U'])+F(849311,4800000))
  kl=max(kl,F(4003314469,25000000000)-T*F(7,10),F(0))
  assert kl<=ku
 fl,fu=F(4*zp,z)*kl,F(4*zp,z)*ku
 sm,sp=eq.get((d,V,T,mode),(F(0),F(1)))
 sl,su=N*sm/4,N*sp/4
 s3=sqrtlo(fl**3/(4*MU))
 sl=max(sl,s3)
 # Pi <22/7 for lower G_m; Pi>3 for upper G_m
 gsl=[outlo(fl**2/(MU+fl*(F(44,7)*T*j)**2)) for j in range(9)]
 gu=[outhi(fu/(6*T*j)**2) for j in range(1,9)]
 chieq=chi_l(sl,fu,T)
 cl=max(chieq,gsl[0]);cu=outhi(su/T-2*sum(gsl[1:]))
 assert 0<=cl<=cu and sl<=su
 # Finite positive-frequency fsum spectral mass at |omega| <= threshold W:
 # F_{<=W} >= F - M3/W². integer W can be selected deterministically.
 omega2=2*MU/fl if fl else None
 mass=fl/2 if fl else F(0)
 rows[d,V,T,mode]={'d':d,'V':V,'T':str(T),'mode':mode,'N':N,'z':z,'active_z':zp,'w4':w4,'K':[str(kl),str(ku)],'F':[str(fl),str(fu)],'M3_U':str(MU),'S':[str(outlo(sl)),str(outhi(su))],'S3_L':str(s3),'chi':[str(cl),str(cu)],'chi_equal_time_L':str(chieq),'G_j_L':[str(x) for x in gsl],'G_j_U':[str(x) for x in gu],'spectral_cutoff_sq':str(omega2) if fl else None,'spectral_fsum_in_band_L':str(mass)}
contr=[]
for T,x in sorted(low.items()):
 q=rows[2,4,T,'Q'];r=rows[2,4,T,'stripe'];a=F(q['chi'][0]); b=F(r['chi'][1]);c=outhi(16*F(x['nonstripe_orbit_U'])/T)
 contr.append({'T':str(T),'Q_L':str(a),'stripe_U':str(b),'nonstripe_U':str(c),'all_mode_gap':str(max(F(0),a-max(b,c))),'stripe_gap':str(max(F(0),a-b))})
json.dump({'rows':list(rows.values()),'checker_vs_other_static':contr},open('response_rows.json','w'),indent=2)
print('rows',len(rows),'positive fsum',sum(F(r['F'][0])>0 for r in rows.values()),'positive chi',sum(F(r['chi'][0])>0 for r in rows.values()),'positive static only',sum(F(r['F'][0])==0 and F(r['chi'][0])>0 for r in rows.values()))
for x in contr:
 if F(x['stripe_gap'])>0 or F(x['all_mode_gap'])>0:print('STRICT',x)
print('all-mode wins',sum(F(x['all_mode_gap'])>0 for x in contr),'stripe wins',sum(F(x['stripe_gap'])>0 for x in contr),'compared',len(contr))
for k in [(2,4,F('1/10'),'Q'),(2,4,F('1/10'),'stripe'),(1,2,F('1/10'),'Q')]:
 print(k,rows[k])
