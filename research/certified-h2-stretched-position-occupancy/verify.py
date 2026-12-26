from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json,hashlib
SCALE=10**45
def ceil(x,n=SCALE):return F(-((-x.numerator*n)//x.denominator),n)
def floor(x,n=SCALE):return F(x.numerator*n//x.denominator,n)
def ex(x):
 # directed e^(-x) from positive exp Taylor; scale divide to x<=1
 assert x>=0
 k=0
 while x>1:x/=2;k+=1
 s=sum(x**j/factorial(j)for j in range(72));t=x**72/factorial(72)/(1-x/73)
 a,b=floor(s),ceil(s+t)
 for j in range(k):a,b=floor(a*a),ceil(b*b)
 return floor(1/b),ceil(1/a)
def rootup(x,den=10**12):return F(isqrt(x.numerator*den*den//x.denominator)+1,den)
def s_lambda(G,w,D2):
 # exact PSD rank-two block uniformly e<=D2. lambda <= min diag and determinant condition.
 lo=0;hi=floor(min(G,w*(1-D2)),10**12)*10**12;assert hi.denominator==1;hi=int(hi)+1
 def ok(k):
  t=F(k,10**12)
  return t<=min(G,w*(1-D2))and t*t-(G+w)*t+G*w*(1-D2)>=0
 while hi-lo>1:
  m=(lo+hi)//2
  if ok(m):lo=m
  else:hi=m
 assert ok(lo);return F(lo,10**12)
A=json.loads(Path('anchors.json').read_text());out=[]
for R,sha,h0,radii in [(10,'dafe8d464b069e7c3624cac6dd84a3ca989df737',F('-0.60059'),[F(7,4),F(9,4),F(3),F(4),F(9,2),F(5)]),(15,'77e250eba936ea906cee3f46def79357d632c21e',F('-.567'),[F(3),F(7,2),F(4),F(9,2),F(5),F(6),F(15,2)])]:
 raw=Path(f'chain_2_O_R{R}_none.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
 o=json.loads(raw);ident=o['instance_id'];assert o['params']=={'N_up':1,'N_dn':1,'R':R,'basis':'none'}and o['boundary']=='O'
 line=next(s for s in A['current']['rows']if s.startswith(ident+','));L=F(line.split(',')[2])
 R=F(R);h1=F(-3,10);G=h1-h0;el,eh=ex(R);e2l,e2h=ex(2*R)
 Slo=el*(1+R+R**2/3);Shi=eh*(1+R+R**2/3)
 Klo=el*(1+R);Khi=eh*(1+R);Jlo=1/R-(1+1/R)*e2h
 assert 0<Slo<=Shi<1 and Jlo>Khi
 Eplus=-F(1,2)-(Jlo+Klo)/(1+Shi);Eminus=-F(1,2)-(Jlo-Khi)/(1-Slo)
 assert max(Eplus,Eminus)<h1
 eps=ceil((max(Eplus,Eminus)-h0)/G,10**12);assert 0<=eps<1
 D2=2*eps-eps*eps
 Mhi=eh*(R**4/60+R**3/4+5*R**2/4+3*R+3)
 assert 6+2*Shi*Mhi<7
 w=F(3,8);assert 2*F(5,2)/(F(5,2)**2+7)>w
 lam=s_lambda(G,w,D2);E1=2*h0+1/R+lam
 # Neutral symmetrized HL spatial trial, direct Hartree W0<0. Signed exchange upper as in audited parent proof.
 assert 4*R**3+18*R*R-15*R-24>0
 Ehi=-1+(1+1/R)*Shi**2+2*Shi*eh
 essential=2*h0+G+1/R
 assert L<=Ehi<E1<=essential
 delta=(Ehi-L)/(E1-L);err=rootup(delta);assert 0<=delta<1
 print(ident,'eps',float(eps),'E1 lower',float(E1),'trial energy upper',float(Ehi),'trace distance',float(err))
 old=next(x for x in A['prior']if x['id']==ident);rr=[]
 for r in radii:
  assert 2*r<=R
  _,e=ex(2*r);p=1-e*(1+2*r+2*r*r);assert p>0
  trial=p*p/(1+Shi*Shi);prob=max(F(0),trial-err);outp=floor(prob,10**9)
  prior_rows=[z for z in old['results']if F(z['radius'])==r]
  old_event=max([F(z['all_single_probability_lower'])for z in prior_rows]+[F(0)])
  old_mean=max([F(z['mean_single_lower'])for z in prior_rows]+[F(0)])
  if prior_rows:assert outp>old_event and outp>old_mean
  rr.append({'radius':str(r),'ground_all_single_lower':str(outp),'old_same_radius_all':str(old_event)if prior_rows else None,'old_same_radius_mean':str(old_mean)if prior_rows else None})
  print('r',r,'all-single',float(outp),'prior event',float(old_event),'prior mean',float(old_mean))
 d=R/2;tail=(d+1)*eh/2;opp=floor((1-tail)**2/(1+Shi**2)-err,10**9);same=1-opp
 print('opposite half-space',float(opp),'same-side upper',float(same))
 out.append({'id':ident,'E0_lower':str(L),'h0':str(h0),'h1':str(h1),'eps':str(eps),'E1_both_even_lower':str(E1),'trial_E_upper':str(ceil(Ehi,10**18)),'trace_distance_upper':str(err),'radii':rr,'ground_opposite_halfspace_lower':str(opp),'ground_same_halfspace_upper':str(same)})
Path('rows.json').write_text(json.dumps(out,indent=2)+'\n')
