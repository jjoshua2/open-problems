"""Small dependency-free exact directed thermodynamic certificate *algebra*.
Input witnesses are assumptions with provenance; this module does not prove operator,
entropy, geometry, source, or universality assumptions. No binary floats accepted.
"""
from dataclasses import dataclass,asdict
from fractions import Fraction
from math import floor,ceil,factorial
from functools import lru_cache
from typing import Literal

class InvalidCertificate(ValueError):pass
def require(c,msg):
 if not c:raise InvalidCertificate(msg)
def Q(x):
 require(not isinstance(x,(float,bool)),"use exact rational, not float/bool")
 try:return Fraction(x)
 except (ValueError,TypeError,ZeroDivisionError)as e:raise InvalidCertificate("invalid rational")from e
def qdown(x,n=12):return Q(floor(Q(x)*10**n))/10**n
def qup(x,n=12):return Q(ceil(Q(x)*10**n))/10**n
@dataclass(frozen=True)
class Interval:
 lo:Fraction;hi:Fraction
 def __post_init__(self):
  object.__setattr__(self,'lo',Q(self.lo));object.__setattr__(self,'hi',Q(self.hi))
  require(self.lo<=self.hi,'empty directed interval')
 @classmethod
 def exact(cls,x):return cls(Q(x),Q(x))
 def __neg__(self):return Interval(-self.hi,-self.lo)
 def __add__(self,b):
  b=iv(b);return Interval(self.lo+b.lo,self.hi+b.hi)
 __radd__=__add__
 def __sub__(self,b):return self+-iv(b)
 def __rsub__(self,b):return iv(b)+-self
 def __mul__(self,b):
  b=iv(b);v=[a*c for a in(self.lo,self.hi)for c in(b.lo,b.hi)];return Interval(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=iv(b);require(b.lo>0 or b.hi<0,'interval division crosses zero')
  return self*Interval(1/b.hi,1/b.lo)
 def __rtruediv__(self,b):return iv(b)/self
def iv(x):return x if isinstance(x,Interval)else Interval.exact(x)
@lru_cache(None)
def _ln_unit(y,N):
 require(1<=y<=2,'ln range reduction')
 z=(y-1)/(y+1);a=2*sum(z**(2*k+1)/Q(2*k+1)for k in range(N))
 return Interval(a,a+2*z**(2*N+1)/((2*N+1)*(1-z*z)))
def ln(x,N=48):
 """Outward binary range reduction, then atanh positive series (works x>0)."""
 x=iv(x);require(x.lo>0,'ln domain')
 def calc(v):
  k=v.numerator.bit_length()-v.denominator.bit_length()
  y=v/Q(2)**k
  if y<1:y*=2;k-=1
  if y>=2:y/=2;k+=1
  a=_ln_unit(qdown(y,30),N).lo;b=_ln_unit(qup(y,30),N).hi
  c=_ln_unit(Q(2),N)
  return Interval(a,b)+k*c
 return Interval(calc(x.lo).lo,calc(x.hi).hi)
def exp(x,N=48,grid=35):
 """Directed Taylor/squaring positive exp, reciprocal for negative; no libm."""
 x=iv(x);require(N>=2 and grid>=8,'precision too small')
 def pos(v):
  k=0;require(v>=0,'positive exp helper')
  while v>Q('1/2'):v/=2;k+=1
  a=sum(v**i/Q(factorial(i))for i in range(N))
  b=a+v**N/(factorial(N)*(1-v/(N+1)))
  l,h=qdown(a,grid),qup(b,grid)
  for _ in range(k):l=qdown(l*l,grid);h=qup(h*h,grid)
  return Interval(l,h)
 def calc(v):return pos(v)if v>=0 else 1/pos(-v)
 return Interval(calc(x.lo).lo,calc(x.hi).hi)
@dataclass(frozen=True)
class Scope:
 model:str
 family:str
 geometry:str
 ensemble:str
 normalization:str
 energy_unit:str
 temperature_unit:str
 parameter_name:str
 parameter_unit:str
 affine_generator:str
 entropy_unit:str
 thermal_energy_scale:Fraction
 observable_units:tuple[tuple[str,str],...]
 # Needed only for exploiting monotonic F vs T. Ordinary Gibbs entropy≥0.
 nonnegative_entropy:bool
 def __post_init__(self):
  for key,val in asdict(self).items():
   if key not in ('nonnegative_entropy','thermal_energy_scale','observable_units'):require(isinstance(val,str)and bool(val.strip()),"missing scope: "+key)
  object.__setattr__(self,'thermal_energy_scale',Q(self.thermal_energy_scale))
  require(self.thermal_energy_scale>0,'thermal unit conversion must be positive')
  units=tuple(tuple(x)for x in self.observable_units)
  require(all(len(x)==2 and all(isinstance(y,str)and y for y in x)for x in units),'observable units must be named')
  require(len(set(x[0]for x in units))==len(units)and 'F' in dict(units),'duplicate or missing F unit')
  require(self.affine_generator=='none'or self.affine_generator in dict(units),'undeclared generator observable')
  object.__setattr__(self,'observable_units',tuple(sorted(units)))
  require(isinstance(self.nonnegative_entropy,bool),'entropy property must be explicit')
@dataclass(frozen=True)
class Point:
 scope:Scope
 parameter:Fraction
 T:Fraction
 def __post_init__(self):
  object.__setattr__(self,'parameter',Q(self.parameter));object.__setattr__(self,'T',Q(self.T))
  require(self.T>=0,'negative T outside schema')
@dataclass(frozen=True)
class Bound:
 point:Point
 observable:str
 direction:Literal['lower','upper']
 value:Fraction
 source:str
 state_class:str='all'
 claim_type:str='input-bound'
 def __post_init__(self):
  object.__setattr__(self,'value',Q(self.value));require(self.direction in('lower','upper'),'direction')
  require(all(isinstance(x,str)and x for x in(self.observable,self.source,self.state_class,self.claim_type)),'missing provenance/observable')
  require(self.observable in dict(self.point.scope.observable_units),'observable not declared in scope')
@dataclass(frozen=True)
class AffineWitness:
 """For the specified class, E≥intercept+slope*x or S≤intercept+slope*x."""
 scope:Scope
 parameter:Fraction
 observable:str
 quantity:Literal['energy-lower','entropy-upper']
 intercept:Fraction
 slope:Fraction
 domain:Interval
 state_class:str
 source:str
 valid_temperatures:Interval|Literal['all_nonnegative']
 def __post_init__(self):
  for k in('parameter','intercept','slope'):object.__setattr__(self,k,Q(getattr(self,k)))
  require(self.quantity in('energy-lower','entropy-upper'),'wrong affine direction')
  require(all(isinstance(x,str)and x for x in(self.observable,self.state_class,self.source)),'missing source/class')
  require(self.observable in dict(self.scope.observable_units),'observable not declared in scope')
  require(self.valid_temperatures=='all_nonnegative'or isinstance(self.valid_temperatures,Interval)and self.valid_temperatures.lo>=0,'state validity must be explicit')
def compatible(a,b):
 require(a==b,'model/family/geometry/ensemble/normalization/units mismatch')
def _affine(E,S,F):
 compatible(E.scope,S.scope);compatible(E.scope,F.point.scope)
 require(E.parameter==S.parameter==F.point.parameter,'parameter mismatch')
 require(E.observable==S.observable,'observable mismatch')
 require(E.quantity=='energy-lower' and S.quantity=='entropy-upper','witness role mismatch')
 require(F.observable=='F'and F.direction=='upper'and F.state_class=='all','unrestricted free-energy upper required')
 require(E.state_class=='all'or S.state_class=='all'or E.state_class==S.state_class,'unproven class relation')
 domain=Interval(max(E.domain.lo,S.domain.lo),min(E.domain.hi,S.domain.hi))
 return domain,S.state_class if E.state_class=='all'else E.state_class
def _valid_T(E,S,T):
 for w in (E,S):
  require(w.valid_temperatures=='all_nonnegative'or w.valid_temperatures.lo<=T.lo<=T.hi<=w.valid_temperatures.hi,'witness outside temperature scope')
def affine_observable(E,S,F):
 """Necessary x bound from E>=e0+e1*x, S<=s0+s1*x, F<=Fu.
 If needed, source domain is intersected; no division through zero."""
 D,cl=_affine(E,S,F);_valid_T(E,S,Interval.exact(F.point.T));T=F.point.T*E.scope.thermal_energy_scale
 c=E.intercept-T*S.intercept;m=E.slope-T*S.slope;r=F.value-c
 provenance=f'({E.source});({S.source});({F.source})'
 if m==0:
  require(r>=0,'empty class: lower exceeds upper')
  return None
 v=r/m;direction='upper'if m>0 else 'lower'
 v=min(D.hi,v)if m>0 else max(D.lo,v)
 require(D.lo<=v<=D.hi,'empty class: affine necessity outside domain')
 return Bound(F.point,E.observable,direction,v,provenance,cl,'affine-entropy-observable')
@dataclass(frozen=True)
class RangeExclusion:
 scope:Scope
 parameter:Fraction
 observable:str
 state_class:str
 T:Interval
 class_domain:Interval
 margin:Fraction
 excluded:bool
 source:str
 claim_type:str='class-exclusion'
def exclude_range(E,S,F,temperatures,class_domain):
 """Strictly check every x in rectangular class_domain and T in temperatures.
 F upper at T0 <= interval.lo propagates by nonnegative entropy.
 Min of bilinear lower F occurs at corners, even if slope changes sign."""
 D,cl=_affine(E,S,F)
 _valid_T(E,S,temperatures)
 require(temperatures.lo>=0 and E.scope.nonnegative_entropy,'temperature monotonicity not authorized')
 require(F.point.T<=temperatures.lo,'upper F evaluated too hot to propagate backward')
 require(D.lo<=class_domain.lo<=class_domain.hi<=D.hi,'class outside witness domain')
 c=[]
 for T0 in (temperatures.lo,temperatures.hi):
  T=T0*E.scope.thermal_energy_scale
  for x in(class_domain.lo,class_domain.hi):c.append(E.intercept+E.slope*x-T*(S.intercept+S.slope*x))
 m=min(c)-F.value
 return RangeExclusion(E.scope,E.parameter,E.observable,cl,temperatures,class_domain,m,m>0,f'{E.source};{S.source};{F.source}')
def monotone_free_at(b,point):
 """F(T) nonincreasing; propagate a single directional bound only in safe direction."""
 compatible(b.point.scope,point.scope)
 require(b.point.parameter==point.parameter,'coupling mismatch')
 require(b.observable=='F' and b.state_class=='all','unrestricted F anchor required')
 require(point.scope.nonnegative_entropy,'thermal monotonicity not authorized')
 require((b.direction=='upper' and b.point.T<=point.T)or(b.direction=='lower' and b.point.T>=point.T),'wrong temperature side')
 return Bound(point,'F',b.direction,b.value,b.source,'all','monotone-temperature-bound')
def concave_secant(Fatg,Fatq,observable):
 """F(q)<=F(g)+(q-g)*A_g for affine H(g)=H0+gA, any Gibbs minimizing state.
 Returns lower A_g if q>g, upper A_g if q<g. Requires supplied upper F(g), lower F(q)."""
 compatible(Fatg.point.scope,Fatq.point.scope)
 require(Fatg.point.T==Fatq.point.T,'temperature mismatch (explicit monotone transfer required)')
 require(Fatg.observable==Fatq.observable=='F' and Fatg.direction=='upper' and Fatq.direction=='lower' and Fatg.state_class==Fatq.state_class=='all','secant needs unrestricted upper F(g) and lower F(q)')
 require(Fatg.point.scope.affine_generator==observable and observable!='none','observable not declared affine Hamiltonian generator')
 d=Fatq.point.parameter-Fatg.point.parameter;require(d!=0,'zero coupling interval')
 v=(Fatq.value-Fatg.value)/d
 return Bound(Fatg.point,observable,'lower'if d>0 else'upper',v,Fatg.source+'; '+Fatq.source,'all','concave-free-energy-secant')
def affine_transform(point,observable,constant,terms,direction,identity_source):
 """Explicit linear identity in same state, sign-aware interval one-sided input endpoints.
 terms: list of (exact coefficient, expected observable name, Bound).
 Identity itself must be proven by caller, cannot infer from names."""
 require(direction in('lower','upper') and identity_source,'missing identity/source')
 val=Q(constant);ss=[identity_source];cl='all'
 for coeff,name,b in terms:
  coeff=Q(coeff);require(b.point==point,'linear observable state mismatch')
  require(b.observable==name,'linear observable name mismatch')
  if cl!='all' and b.state_class!='all':require(cl==b.state_class,'unproven class relation')
  if b.state_class!='all':cl=b.state_class
  if coeff:
   wanted=direction if coeff>0 else('upper'if direction=='lower'else'lower')
   require(b.direction==wanted,'wrong bound direction for coefficient')
   val+=coeff*b.value;ss.append(b.source)
 return Bound(point,observable,direction,val,'; '.join(ss),cl,'affine-observable-identity')
