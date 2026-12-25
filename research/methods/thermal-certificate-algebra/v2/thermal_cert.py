"""Dependency-free directed thermodynamic certificate *algebra* (schema v2).
Input witnesses are assumptions with provenance; not a verifier of their physics.
Exact rational arithmetic. Explicit equilibrium/all-state quantifier and domain.
"""
from dataclasses import dataclass, asdict, field
from fractions import Fraction
from math import floor, ceil, factorial
from functools import lru_cache
from typing import Literal

class InvalidCertificate(ValueError): pass
def require(c,msg):
 if not c: raise InvalidCertificate(msg)
def Q(x):
 require(type(x) in (int,str,Fraction),"use exact int, Fraction, or rational string; not float/bool")
 try: return Fraction(x)
 except (ValueError,TypeError,ZeroDivisionError) as e: raise InvalidCertificate("invalid rational") from e
def precision(n,minimum=0):
 require(type(n) is int and n>=minimum,f"precision must be integer >= {minimum}")
 return n
def qdown(x,n=12):
 d=10**precision(n); return Q(floor(Q(x)*d))/d
def qup(x,n=12):
 d=10**precision(n); return Q(ceil(Q(x)*d))/d

def named(x):
 return type(x) is str and bool(x.strip())
def class_relation(a,b):
 require(a=='all' or b=='all' or a==b,"unproven class relation")
 return b if a=='all' else a
Quantifier=Literal['equilibrium','all_states']
def quan(x):
 require(x in ('equilibrium','all_states') and type(x) is str,'explicit state quantifier required')
 return x
def qmeet(a,b):
 return 'equilibrium' if 'equilibrium' in (quan(a),quan(b)) else 'all_states'

@dataclass(frozen=True)
class Interval:
 lo:Fraction;hi:Fraction
 def __post_init__(self):
  object.__setattr__(self,'lo',Q(self.lo));object.__setattr__(self,'hi',Q(self.hi))
  require(self.lo<=self.hi,'empty directed interval')
 @classmethod
 def exact(cls,x): return cls(Q(x),Q(x))
 def __neg__(self): return Interval(-self.hi,-self.lo)
 def __add__(self,b):
  b=iv(b);return Interval(self.lo+b.lo,self.hi+b.hi)
 __radd__=__add__
 def __sub__(self,b): return self+-iv(b)
 def __rsub__(self,b): return iv(b)+-self
 def __mul__(self,b):
  b=iv(b);v=[a*c for a in(self.lo,self.hi)for c in(b.lo,b.hi)]
  return Interval(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=iv(b);require(b.lo>0 or b.hi<0,'interval division crosses zero')
  return self*Interval(1/b.hi,1/b.lo)
 def __rtruediv__(self,b):return iv(b)/self
def iv(x): return x if isinstance(x,Interval) else Interval.exact(x)
def intersect(a,b):
 require(isinstance(a,Interval) and isinstance(b,Interval),'expected directed intervals')
 return Interval(max(a.lo,b.lo),min(a.hi,b.hi))
@lru_cache(None)
def _ln_unit(y,N):
 require(1<=y<=2,'ln range reduction')
 z=(y-1)/(y+1);a=2*sum(z**(2*k+1)/Q(2*k+1) for k in range(N))
 return Interval(a,a+2*z**(2*N+1)/((2*N+1)*(1-z*z)))
def ln(x,N=48):
 """Outward binary range reduction, then atanh positive series (x>0)."""
 precision(N,1);x=iv(x);require(x.lo>0,'ln domain')
 def calc(v):
  k=v.numerator.bit_length()-v.denominator.bit_length();y=v/Q(2)**k
  if y<1:y*=2;k-=1
  if y>=2:y/=2;k+=1
  a=_ln_unit(qdown(y,30),N).lo;b=_ln_unit(qup(y,30),N).hi
  c=_ln_unit(Q(2),N)
  return Interval(a,b)+k*c
 return Interval(calc(x.lo).lo,calc(x.hi).hi)
def exp(x,N=48,grid=35):
 """Directed Taylor/squaring positive exp, reciprocal for negative."""
 precision(N,2);precision(grid,8);x=iv(x)
 def pos(v):
  k=0;require(v>=0,'positive exp helper')
  while v>Q('1/2'):v/=2;k+=1
  a=sum(v**i/Q(factorial(i)) for i in range(N));b=a+v**N/(factorial(N)*(1-v/(N+1)))
  l,h=qdown(a,grid),qup(b,grid)
  for _ in range(k): l=qdown(l*l,grid);h=qup(h*h,grid)
  return Interval(l,h)
 def calc(v):return pos(v) if v>=0 else 1/pos(-v)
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
 nonnegative_entropy:bool
 def __post_init__(self):
  for key in ('model','family','geometry','ensemble','normalization','energy_unit','temperature_unit','parameter_name','parameter_unit','affine_generator','entropy_unit'):
   require(named(getattr(self,key)),"missing scope: "+key)
  require(type(self.nonnegative_entropy) is bool,'entropy property must be explicit boolean')
  suffixes={'per site':'/site','total':' total','per electron':'/electron','per bond':'/bond'}
  require(self.normalization in suffixes,'unsupported normalization')
  require(not any(ch.isspace() for ch in self.energy_unit) and '/' not in self.energy_unit,
          'energy_unit must name base energy, not normalized energy or entropy')
  require(self.energy_unit.lower() not in ('unitless','dimensionless','entropy','kbt','kb','kelvin','k','s'),
          'energy_unit cannot be dimensionless entropy/temperature')
  expected_F=self.energy_unit+suffixes[self.normalization]
  require(self.entropy_unit=='S/kB '+self.normalization,'entropy must be dimensionless S/kB with matching normalization')
  object.__setattr__(self,'thermal_energy_scale',Q(self.thermal_energy_scale))
  require(self.thermal_energy_scale>0,'thermal unit conversion must be positive')
  require(self.temperature_unit=='kelvin' or (self.temperature_unit.startswith('kBT/') and
          named(self.temperature_unit[4:]) and not any(ch.isspace() for ch in self.temperature_unit[4:]) and
          '/' not in self.temperature_unit[4:]),'temperature must be kelvin or dimensionless kBT/<base energy>')
  if self.temperature_unit=='kBT/'+self.energy_unit:
   require(self.thermal_energy_scale==1,'same thermal and base energy units require conversion 1')
  require(type(self.observable_units) in (tuple,list),'observable units must be a sequence')
  require(all(type(x) in (tuple,list) and len(x)==2 and all(named(y) for y in x)
              for x in self.observable_units),'observable units must be named')
  units=tuple(tuple(x) for x in self.observable_units)
  require(len(set(x[0] for x in units))==len(units) and 'F' in dict(units),'duplicate or missing F unit')
  require(dict(units)['F']==expected_F,'free-energy unit must match base energy and normalization')
  if self.affine_generator!='none':
   require(self.affine_generator!='F','equilibrium free energy is not a Hamiltonian generator observable')
   require(self.affine_generator in dict(units),'undeclared generator observable')
   gu=expected_F if self.parameter_unit=='dimensionless' else expected_F+'/('+self.parameter_unit+')'
   require(dict(units)[self.affine_generator]==gu,'affine generator must have F units divided by declared parameter units')
  object.__setattr__(self,'observable_units',tuple(sorted(units)))

@dataclass(frozen=True)
class Point:
 scope:Scope
 parameter:Fraction
 T:Fraction
 def __post_init__(self):
  require(isinstance(self.scope,Scope),'point needs typed scope')
  object.__setattr__(self,'parameter',Q(self.parameter));object.__setattr__(self,'T',Q(self.T))
  require(self.T>=0,'negative T outside schema')

@dataclass(frozen=True)
class DomainCondition:
 """Predicate: the named expectation belongs to this closed interval."""
 observable:str
 domain:Interval
 def __post_init__(self):
  require(named(self.observable) and isinstance(self.domain,Interval),'invalid domain condition')

def conditions(scope,cs):
 require(type(cs) in (tuple,list),'conditions must be a sequence of DomainCondition')
 m={}
 for c in cs:
  require(isinstance(c,DomainCondition),'untyped domain condition')
  require(c.observable in dict(scope.observable_units),'condition on undeclared observable')
  m[c.observable]=intersect(m[c.observable],c.domain) if c.observable in m else c.domain
 return tuple(DomainCondition(name,d) for name,d in sorted(m.items()))

@dataclass(frozen=True)
class Bound:
 point:Point
 observable:str
 direction:Literal['lower','upper']
 value:Fraction
 source:str
 state_class:str='all'
 claim_type:str='input-bound'
 state_quantifier:Quantifier=field(kw_only=True)
 conditions:tuple[DomainCondition,...]=field(default=(),kw_only=True)
 def __post_init__(self):
  require(isinstance(self.point,Point),'bound needs typed point')
  object.__setattr__(self,'value',Q(self.value));require(self.direction in ('lower','upper'),'direction')
  require(all(named(x) for x in (self.observable,self.source,self.state_class,self.claim_type)),'missing provenance/observable')
  require(self.observable in dict(self.point.scope.observable_units),'observable not declared in scope')
  quan(self.state_quantifier)
  object.__setattr__(self,'conditions',conditions(self.point.scope,self.conditions))
  # F denotes the equilibrium optimum here; variational functionals of arbitrary
  # states are represented through energy/entropy witnesses, not as F Bound.
  if self.observable=='F':
   require(self.state_quantifier=='equilibrium','F bound must describe equilibrium optimum')
  for cond in self.conditions:
   if cond.observable==self.observable:
    require(self.value>=cond.domain.lo if self.direction=='upper' else self.value<=cond.domain.hi,
            'bound contradicts its asserted domain')

@dataclass(frozen=True)
class AffineWitness:
 """For specified quantifier/class and x-domain: E>=intercept+slope*x or S/kB<=..."""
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
 state_quantifier:Quantifier=field(kw_only=True)
 def __post_init__(self):
  require(isinstance(self.scope,Scope) and isinstance(self.domain,Interval),'witness needs typed scope and domain')
  for k in ('parameter','intercept','slope'):object.__setattr__(self,k,Q(getattr(self,k)))
  require(self.quantity in ('energy-lower','entropy-upper'),'wrong affine direction')
  require(all(named(x) for x in (self.observable,self.state_class,self.source)),'missing source/class')
  require(self.observable in dict(self.scope.observable_units),'observable not declared in scope')
  require(self.valid_temperatures=='all_nonnegative' or isinstance(self.valid_temperatures,Interval) and self.valid_temperatures.lo>=0,
          'state validity must be explicit')
  quan(self.state_quantifier)

def compatible(a,b):
 require(isinstance(a,Scope) and isinstance(b,Scope) and a==b,
         'model/family/geometry/ensemble/normalization/units mismatch')
def free_anchor(b,role=None):
 require(isinstance(b,Bound) and b.observable=='F' and b.state_quantifier=='equilibrium' and
         b.state_class=='all' and not b.conditions and (role is None or b.direction==role),
         'unrestricted equilibrium free-energy anchor required')
def _affine(E,S,F):
 require(isinstance(E,AffineWitness) and isinstance(S,AffineWitness),'typed affine witnesses required')
 free_anchor(F,'upper');compatible(E.scope,S.scope);compatible(E.scope,F.point.scope)
 require(E.parameter==S.parameter==F.point.parameter,'parameter mismatch')
 require(E.observable==S.observable,'observable mismatch')
 require(E.quantity=='energy-lower' and S.quantity=='entropy-upper','witness role mismatch')
 cl=class_relation(E.state_class,S.state_class)
 return intersect(E.domain,S.domain),cl
def _valid_T(E,S,T):
 require(isinstance(T,Interval) and T.lo>=0,'nonnegative typed temperature interval required')
 for w in (E,S):
  require(w.valid_temperatures=='all_nonnegative' or w.valid_temperatures.lo<=T.lo<=T.hi<=w.valid_temperatures.hi,
          'witness outside temperature scope')

def affine_observable(E,S,F):
 """Necessary equilibrium x bound, conditioned on the intersected witness domain."""
 D,cl=_affine(E,S,F);_valid_T(E,S,Interval.exact(F.point.T));T=F.point.T*E.scope.thermal_energy_scale
 c=E.intercept-T*S.intercept;m=E.slope-T*S.slope;r=F.value-c
 provenance=f'({E.source});({S.source});({F.source})'
 if m==0:
  require(r>=0,'empty equilibrium class/domain: lower exceeds upper')
  return None
 v=r/m;direction='upper' if m>0 else 'lower'
 v=min(D.hi,v) if m>0 else max(D.lo,v)
 require(D.lo<=v<=D.hi,'empty equilibrium class/domain: affine necessity outside domain')
 return Bound(F.point,E.observable,direction,v,provenance,cl,'affine-entropy-observable-in-domain',
              state_quantifier='equilibrium',conditions=(DomainCondition(E.observable,D),))

@dataclass(frozen=True)
class RangeExclusion:
 """Predicate on equilibrium states in state_class, T, and observable class_domain.
 Never asserts absence of the entire class outside that rectangular domain.
 """
 scope:Scope
 parameter:Fraction
 observable:str
 state_class:str
 T:Interval
 class_domain:Interval
 margin:Fraction
 excluded:bool
 source:str
 state_quantifier:Literal['equilibrium']=field(default='equilibrium',init=False)
 claim_type:str=field(default='equilibrium-domain-exclusion',init=False)
 def __post_init__(self):
  require(isinstance(self.scope,Scope) and isinstance(self.T,Interval) and self.T.lo>=0 and
          isinstance(self.class_domain,Interval),'typed exclusion predicate required')
  require(named(self.observable) and self.observable in dict(self.scope.observable_units) and
          named(self.state_class) and named(self.source),'missing exclusion predicate/provenance')
  object.__setattr__(self,'parameter',Q(self.parameter));object.__setattr__(self,'margin',Q(self.margin))
  require(type(self.excluded) is bool and self.excluded==(self.margin>0),'exclusion flag must equal strict positive margin')

def exclude_range(E,S,F,temperatures,class_domain):
 """Exclude only equilibrium x in specified rectangle, by strict bilinear corner test."""
 D,cl=_affine(E,S,F);_valid_T(E,S,temperatures)
 require(E.scope.nonnegative_entropy,'temperature monotonicity not authorized')
 require(F.point.T<=temperatures.lo,'upper F evaluated too hot to propagate backward')
 require(isinstance(class_domain,Interval) and D.lo<=class_domain.lo<=class_domain.hi<=D.hi,
         'class outside witness domain')
 c=[]
 for T0 in (temperatures.lo,temperatures.hi):
  T=T0*E.scope.thermal_energy_scale
  for x in (class_domain.lo,class_domain.hi):c.append(E.intercept+E.slope*x-T*(S.intercept+S.slope*x))
 m=min(c)-F.value
 return RangeExclusion(E.scope,E.parameter,E.observable,cl,temperatures,class_domain,m,m>0,f'{E.source};{S.source};{F.source}')

def monotone_free_at(b,point):
 """Propagate unrestricted equilibrium F only in safe direction."""
 free_anchor(b);require(isinstance(point,Point),'typed point required')
 compatible(b.point.scope,point.scope)
 require(b.point.parameter==point.parameter,'coupling mismatch')
 require(point.scope.nonnegative_entropy,'thermal monotonicity not authorized')
 require((b.direction=='upper' and b.point.T<=point.T) or
         (b.direction=='lower' and b.point.T>=point.T),'wrong temperature side')
 return Bound(point,'F',b.direction,b.value,b.source,'all','monotone-temperature-bound',state_quantifier='equilibrium')

def concave_secant(Fatg,Fatq,observable):
 """Equilibrium generator expectation bound from unconditional F(g) upper and F(q) lower."""
 free_anchor(Fatg,'upper');free_anchor(Fatq,'lower')
 compatible(Fatg.point.scope,Fatq.point.scope)
 require(Fatg.point.T==Fatq.point.T,'temperature mismatch (explicit monotone transfer required)')
 require(Fatg.point.scope.affine_generator==observable and observable!='none',
         'observable not declared affine Hamiltonian generator')
 d=Fatq.point.parameter-Fatg.point.parameter;require(d!=0,'zero coupling interval')
 v=(Fatq.value-Fatg.value)/d
 return Bound(Fatg.point,observable,'lower' if d>0 else 'upper',v,Fatg.source+'; '+Fatq.source,
              'all','concave-free-energy-secant',state_quantifier='equilibrium')

def affine_transform(point,observable,constant,terms,direction,identity_source,*,
                     identity_quantifier:Quantifier,identity_state_class='all',identity_conditions=()):
 """Linear identity for specified state quantifier/class/domain, preserving nonzero premise restrictions.
 Identity itself is supplied by the caller. Zero coefficients add no premise.
 """
 require(isinstance(point,Point),'typed point required')
 require(direction in ('lower','upper') and named(identity_source) and named(identity_state_class),
         'missing identity/source/class')
 q=quan(identity_quantifier);val=Q(constant);ss=[identity_source];cl=identity_state_class
 cs=list(conditions(point.scope,identity_conditions))
 require(type(terms) in (tuple,list),'linear terms must be a sequence')
 for item in terms:
  require(type(item) in (tuple,list) and len(item)==3,'invalid linear term')
  coeff,name,b=item;coeff=Q(coeff)
  if not coeff:continue
  require(isinstance(b,Bound) and b.point==point,'linear observable state mismatch')
  require(b.observable==name,'linear observable name mismatch')
  cl=class_relation(cl,b.state_class);q=qmeet(q,b.state_quantifier)
  wanted=direction if coeff>0 else ('upper' if direction=='lower' else 'lower')
  require(b.direction==wanted,'wrong bound direction for coefficient')
  val+=coeff*b.value;ss.append(b.source);cs.extend(b.conditions)
 return Bound(point,observable,direction,val,'; '.join(ss),cl,'affine-observable-identity',
              state_quantifier=q,conditions=tuple(cs))
