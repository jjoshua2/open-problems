from fractions import Fraction as Q
from mpmath import iv
from math import prod
import json
iv.dps=50;I=iv.mpf;pi=iv.pi
def v(x):return I(x.numerator)/x.denominator
def ep(x,hi=False):
 s,m,e,b=x._mpi_[int(hi)]
 assert m>=0 and b>=0 and (m==0 or m.bit_length()==b)
 return Q((-1 if s else 1)*m*(1<<max(e,0)),1<<max(-e,0))
def floor(x,d=10**9):return Q(x.numerator*d//x.denominator,d)
T=(9*pi/32)**(I(2)/3)/2;beta=1/T;n0=3/(32*pi)
assert T>I('.45') and T<I('.47')
# Exactly pressure-certified witness family at fixed physical T,mu,R. Density ratio s=(2/rs)^3.
def transport(a,L,mu,R):
 s=1/a**3;c=3*R*R/80;self=3/(5*R)
 return mu-self-c*s+(L-mu+self+c)/s
def surface(a,t,mid):
 # Old independently reviewed conditional ground anchor and thermal density surface.
 def L0(g):
  return (1-2*g)*Q('.27623764')+2*g*Q('.1252875') if g<=Q('.5') else Q('.3502875')-Q('.45')*g
 A={Q(0):Q('-.530661869'),Q('.5'):Q('-2.633437')/4,Q(1):mid,Q(2):Q('-.297648')*4}
 def L1(g):
  l,u=(Q(0),Q('.5')) if g<=Q('.5') else ((Q('.5'),Q(1)) if g<=1 else (Q(1),Q(2)))
  x=(g-l)/(u-l);return A[l]*(1-x)+A[u]*x
 if t==1:return L1(a)/(a*a)
 if not 0<t<1:return None
 l=max(Q(0),(a-2*(1-t))/t);u=min(Q(2),a/t)
 assert l<=u
 opts=[l,u]+[x for x in(Q('.5'),Q(1),(a-Q('.5')*(1-t))/t) if l<=x<=u]
 return max((1-t)*L0((a-t*g)/(1-t))+t*L1(g) for g in opts)/(a*a)
def upper(a,t):
 return min(Q('.763143205828')+t*Q('-1.266480344354')+a*Q('-.191065489890'),
 Q('.276238')+a*Q('-.2290825'),
 Q('.781172130520')+t*Q('-1.311833991865')+a*Q('-.086924699237'))/(a*a)
# independent elementary ideal F lower at fixed physical T; approximate mu proposal only.
# Monotonic occupation upper at left, k^4 at right. Infinite Gaussian tail omitted via recurrence.
def ideal(mu,a):
 h=Q(1,1000);A=Q(18);N=int(A/h);total=I(0);M=v(mu)
 for i in range(N):
  l=h*i;r=l+h
  f=1/(1+iv.exp(beta*(v(l*l/2)-M)))
  total+=v(h*r**4)*f
 # f <= exp(beta mu) exp(-k²/(2T)); b=2T_hi=.94, finite recurrence.
 b=Q('.94')
 e=iv.exp(beta*M-v(A*A/b))
 tail=e*v(b*A**3/2+3*b*b*A/4+3*b**3/(8*A))
 P0=beta/(6*pi*pi)*(total+tail)
 F=M-2*T/(n0/v(a**3))*P0
 return floor(ep(F)-Q('.898334805074170')/(2*a))
p0=Q('-.81741107');mu0=Q('.155007252');R0=Q('1.357688689')
p1=Q('-.81824055');mu1=Q('.1442485');R1=Q('1.393858')
rows=[]
for sa,sm in [('.5','1.735906353'),('.6','1.116334063'),('.8','.411579775'),('.9','.180068511'),('1','-.009880447'),('1.1','-.171427294'),('1.2','-.312452695'),('1.5','-.654922187'),('2','-1.073147725')]:
 a=Q(sa);t=a*a;assert 0<a<=2
 L=transport(a,p0,mu0,R0);old=transport(a,p1,mu1,R1);basic=ideal(Q(sm),a);U=upper(a,t)
 old_surface=surface(a,t,Q('-.821513'));updated=surface(a,t,p0)
 assert L<=U and old<=U and basic<=U
 if updated is not None:assert updated<=U
 row=dict(rs=str(2*a),theta=str(t),new=str(L),credit=str(old),basic=str(basic),old_surface=str(old_surface)if old_surface is not None else None,updated_surface=str(updated)if updated is not None else None,upper=str(U),strongest=str(max([L,old,basic]+([updated]if updated is not None else []))),new_vs_credit=L>old,new_vs_basic=L>basic,new_vs_updated=(L>updated if updated is not None else None))
 rows.append(row)
 print(row['rs'],row['theta'],*[float(Q(row[x]))if row[x] is not None else None for x in ['new','credit','basic','updated_surface','upper']],flush=True)
print('ROWS='+json.dumps(rows,separators=(',',':')))

# Exact sign/crossover of two valid certificate functions; not physical transition.
def coeff(L,mu,R):
 A=mu-3/(5*R);C=3*R*R/80;B=L-A+C
 return A,B,-C
aa,bb,cc=[x-y for x,y in zip(coeff(p0,mu0,R0),coeff(p1,mu1,R1))]
assert aa<0 and bb<0 and cc>0
def p(s):return aa*s+bb+cc*s*s
rlo=Q('2.097');rhi=Q('2.098')
assert p((2/rlo)**3)>0 and p((2/rhi)**3)<0
assert sum(x['new_vs_credit']for x in rows)==5
assert sum(x['new_vs_basic']for x in rows)==5
assert sum(x['new_vs_updated'] is True for x in rows)==2
for x in rows:
 a=Q(x['rs'])/2
 assert x['new_vs_credit']==(p(1/a**3)>0)
 assert x['strongest']==str(max([Q(x['new']),Q(x['credit']),Q(x['basic'])]+([Q(x['updated_surface'])]if x['updated_surface']is not None else [])))
print('CROSSOVER',json.dumps(dict(A=str(aa),B=str(bb),C=str(cc),rs_bracket=[str(rlo),str(rhi)],sign_at_lo=str(p((2/rlo)**3)),sign_at_hi=str(p((2/rhi)**3)))))
