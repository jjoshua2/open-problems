from fractions import Fraction as Q
from mpmath import iv
iv.dps=50;I=iv.mpf;pi=iv.pi
def v(x):return I(x.numerator)/x.denominator
def low(x):
 s,m,e,b=x._mpi_[0];assert m>=0 and b>=0
 return Q((-1 if s else 1)*m*(1<<max(e,0)),1<<max(-e,0))
n=3/(32*pi)
def ideal(g,tau,mu):
 T=v(tau)*(9*pi/32)**(I(2)/3)/2;beta=1/T
 assert T>v(Q('.45')*tau) and T<v(Q('.47')*tau)
 h=Q(1,1000);K=Q(18);M=v(mu);total=I(0)
 for i in range(int(K/h)):
  l=h*i;r=l+h
  total+=v(h*r**4)/(1+iv.exp(beta*(v(l*l/2)-M)))
 b=Q('.94')*tau
 tail=iv.exp(beta*M-v(K*K/b))*v(b*K**3/2+3*b*b*K/4+3*b**3/(8*K))
 P0=beta/(6*pi*pi)*(total+tail)
 F=(M-2*T/n*P0-v(g)*I('.898334805074170')/2)/v(g*g)
 L=low(F);return Q((L*10**9).numerator//(L*10**9).denominator,10**9)
def surface(g,t):
 A={Q(0):Q('-.530661869'),Q('.5'):Q('-2.633437')/4,Q(1):Q('-.81741107'),Q(2):Q('-.297648')*4}
 def L0(g):
  return (1-2*g)*Q('.27623764')+2*g*Q('.1252875') if g<=Q('.5') else Q('.3502875')-Q('.45')*g
 def L1(g):
  a,b=(Q(0),Q('.5')) if g<=Q('.5') else ((Q('.5'),Q(1)) if g<=1 else (Q(1),Q(2)))
  x=(g-a)/(b-a);return A[a]*(1-x)+A[b]*x
 assert 0<t<1
 l=max(Q(0),(g-2*(1-t))/t);u=min(Q(2),g/t)
 opts=[l,u]+[x for x in (Q('.5'),Q(1),(g-Q('.5')*(1-t))/t)if l<=x<=u]
 return max((1-t)*L0((g-t*x)/(1-t))+t*L1(x)for x in opts)/(g*g)
for g,t,mu in map(lambda a:map(Q,a),(('3/4','17/20','.115070630'),('3/2','23/20','-.148498134'))):
 L=ideal(g,t,mu);print(str(g),str(t),'basic',str(L),'surface',str(surface(g,t))if t<1 else 'not applicable',flush=True)
