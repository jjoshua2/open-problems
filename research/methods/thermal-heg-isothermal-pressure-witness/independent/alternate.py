from fractions import Fraction as Q
from mpmath import iv
import json,sys
from itertools import combinations
iv.dps=60;I=iv.mpf;pi=iv.pi
def v(x):x=Q(x);return I(x.numerator)/x.denominator
def lower(x):
 s,m,e,b=x._mpi_[0];return Q((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def floor(x):return Q((x*10**9).__floor__(),10**9)
rows=json.loads(sys.argv[1]);cross=json.loads(sys.argv[2])
new=(Q('-.81741107'),Q('.155007252'),Q('1.357688689'));old=(Q('-.81824055'),Q('.1442485'),Q('1.393858'))
def law(r,w):
 L,mu,R=w
 # substitute density physical rs^-3 from n0/n and neutral exactly.
 a=r/2;ninv=a**3;C=3*R**2/80;S=3/(5*R)
 return mu-S-C/ninv+ninv*(L-mu+S+C)
def scaled(r,w):
 L,mu,R=w;a=r/2;t=a*a;root=a
 return (t*t*root*L+(t-t*t*root)*mu+a*(3/(5*R)*(t*t-root)+3*R**2/80*(t*t-1/t)))/a**2
# lower surface via all vertices of convex hull (choose two barycentric weights on each fixed t slice)
def old_surface(a,t,mid):
 if t>1:return None
 if t==1:
  p=[(Q(0),Q('-.530661869')),(Q('.5'),Q('-2.633437')/4),(Q(1),mid),(Q(2),Q('-.297648')*4)]
  return max((y+(Y-y)*(a-x)/(X-x)) for (x,y),(X,Y) in combinations(p,2) if x<=a<=X)/a**2
 bottom=[(Q(0),Q('.27623764')),(Q('.5'),Q('.1252875')),(Q(2),Q('.3502875')-Q('.45')*2)]
 top=[(Q(0),Q('-.530661869')),(Q('.5'),Q('-2.633437')/4),(Q(1),mid),(Q(2),Q('-.297648')*4)]
 # Minkowski sum of convex hulls at fixed t: all pairs of vertex combinations then secants.
 points=[((1-t)*x+t*X,(1-t)*y+t*Y) for x,y in bottom for X,Y in top]
 vals=[y for x,y in points if x==a]
 for (x,y),(X,Y) in combinations(points,2):
  if x>X:x,y,X,Y=X,Y,x,y
  if x<=a<=X and x<X:vals.append(y+(Y-y)*(a-x)/(X-x))
 return max(vals)/a**2
T=(9*pi/32)**(I(2)/3)/2;beta=1/T;n0=3/(32*pi)
mus=list(map(Q,['1.735906353','1.116334063','.411579775','.180068511','-.009880447','-.171427294','-.312452695','-.654922187','-1.073147725']))
# independent direct log rectangle upper: no pressure integration-by-parts.
def basic_direct(a,mu):
 h=Q(1,1000);A=18;S=I(0)
 for j in range(A*1000):
  l=j*h;r=l+h
  S+=v(h*r*r)*iv.ln(1+iv.exp(beta*(v(mu)-v(l*l/2))))
 b=Q('.94')
 tail=iv.exp(beta*v(mu)-v(Q(A*A)/b))*v(b*A/2+b*b/(4*A))
 F=v(mu)-2*T*(S+tail)/(2*pi*pi*(n0/v(a**3)))
 return floor(lower(F)-Q('.898334805074170')/(2*a))
direct_wins=0
for row,mu in zip(rows,mus):
 r=Q(row['rs']);a=r/2;t=a*a
 for key,w in [('new',new),('credit',old)]:assert law(r,w)==scaled(r,w)==Q(row[key])
 for k,mid in [('old_surface',Q('-.821513')),('updated_surface',new[0])]:
  x=old_surface(a,t,mid);assert x==(Q(row[k]) if row[k] is not None else None)
 U=min(Q('.763143205828')+t*Q('-1.266480344354')+a*Q('-.191065489890'),Q('.276238')+a*Q('-.2290825'),Q('.781172130520')+t*Q('-1.311833991865')+a*Q('-.086924699237'))/a**2
 assert U==Q(row['upper'])
 B=basic_direct(a,mu);direct_wins+=law(r,new)>B
 assert B<=U
 print('row',r,'direct log basic',float(B),'author by-parts basic',float(Q(row['basic'])),'new wins',law(r,new)>B,flush=True)
 assert row['strongest']==str(max(Q(row[k])for k in ('new','credit','basic','updated_surface')if row[k] is not None))
# coefficients by evaluating at s=1,2,3 then exact linear solve; direct no formula copy
def poly(s,w):
 L,m,R=w;C=3*R**2/80;ss=3/(5*R);return (m-ss)*s-C*s*s+L-m+ss+C
p=lambda s:poly(s,new)-poly(s,old)
p1,p2,p3=map(p,[Q(1),Q(2),Q(3)]);C=(p3-2*p2+p1)/2;A=p2-p1-3*C;B=p1-A-C
assert [A,B,C]==[Q(cross[k])for k in ['A','B','C']]
assert C>0 and B<0 and A<0
for key,r in zip(['sign_at_lo','sign_at_hi'],cross['rs_bracket']):assert p((2/Q(r))**3)==Q(cross[key])
assert p((Q(2)/Q(cross['rs_bracket'][0]))**3)>0>p((Q(2)/Q(cross['rs_bracket'][1]))**3)
print('all rational transport, coordinate equivalence, old/new hull and upper values, exact root and signs match; direct-log baseline wins',direct_wins)
