from thermal_cert import *
from dataclasses import replace
from itertools import product
from fractions import Fraction as F
S=Scope('toy','H(g)=H0+gA','finite torus 4','canonical n=4','total','J','kBT/J','g','J','x','S/kB total',1,(('F','J total'),('x','unitless'),('y','unitless')),True)
P=Point(S,1,1);U=Bound(P,'F','upper',6,'audited-toy')
E=AffineWitness(S,1,'x','energy-lower',7,-2,Interval(-1,2),'all','toy','all_nonnegative')
A=AffineWitness(S,1,'x','entropy-upper',0,0,Interval(-1,2),'all','toy','all_nonnegative')
assert affine_observable(E,A,U).direction=='lower' and affine_observable(E,A,U).value==F(1,2)
assert affine_observable(replace(E,slope=2),A,U).direction=='upper' and affine_observable(replace(E,slope=2),A,U).value==-F(1,2)
assert affine_observable(replace(E,intercept=6,slope=0),A,U) is None
def reject(label,fn):
 try: fn()
 except InvalidCertificate: print('REJECT',label);return
 raise AssertionError('accepted invalid '+label)
reject('zero slope inconsistent',lambda:affine_observable(replace(E,slope=0),A,U))
for name,value in [('model','other'),('family','nonaffine'),('geometry','open'),('ensemble','grand canonical'),('normalization','per site'),('energy_unit','Ha'),('temperature_unit','K'),('parameter_name','U'),('parameter_unit','eV'),('entropy_unit','J/K'),('thermal_energy_scale',2),('observable_units',(('F','J total'),('x','J total'),('y','unitless'))),('nonnegative_entropy',False)]:
 reject('scope '+name,lambda n=name,v=value:affine_observable(E,replace(A,scope=replace(S,**{n:v})),U))
reject('mismatched affine parameter',lambda:affine_observable(E,replace(A,parameter=2),U))
reject('unproven class intersection',lambda:affine_observable(replace(E,state_class='C'),replace(A,state_class='D'),U))
reject('conditional F anchor',lambda:affine_observable(E,A,replace(U,state_class='C')))
reject('F anchor reversed',lambda:affine_observable(E,A,replace(U,direction='lower')))
reject('empty witness domain',lambda:affine_observable(E,replace(A,domain=Interval(3,4)),U))
reject('outside explicit range',lambda:exclude_range(E,A,U,Interval(1,2),Interval(-2,1)))
reject('temperature out of range',lambda:affine_observable(E,replace(A,valid_temperatures=Interval(0,F(1,2))),U))
assert not exclude_range(replace(E,intercept=6,slope=0),A,U,Interval(1,2),Interval(-1,2)).excluded
reject('negative entropy premise absent',lambda:monotone_free_at(replace(U,point=Point(replace(S,nonnegative_entropy=False),1,1)),Point(replace(S,nonnegative_entropy=False),1,2)))
for q in [F(0),F(2)]:
 B=Bound(Point(S,q,1),'F','lower',4,'toy')
 R=concave_secant(U,B,'x');assert R.direction==('upper'if q<1 else'lower') and R.value==(4-6)/(q-1)
reject('zero secant',lambda:concave_secant(U,replace(U,direction='lower'),'x'))
reject('secant different state class',lambda:concave_secant(U,Bound(Point(S,2,1),'F','lower',4,'toy','C'),'x'))
X=Bound(P,'x','upper',3,'toy');Y=Bound(P,'y','lower',2,'toy')
Z=affine_transform(P,'x',1,[(-2,'x',X),(3,'y',Y)],'lower','toy identity')
assert Z.value==1 and Z.direction=='lower'
reject('negative coefficient reversed upper',lambda:affine_transform(P,'x',1,[(-2,'x',X)],'upper','toy identity'))
reject('different state point',lambda:affine_transform(P,'x',1,[(-2,'x',replace(X,point=Point(S,2,1)))],'lower','toy identity'))
reject('different observable name',lambda:affine_transform(P,'x',1,[(-2,'y',X)],'lower','toy identity'))
reject('zero denominator interval',lambda:Interval(-1,1)/Interval(0,1))
for aa,bb,cc,dd in product(range(-3,4),repeat=4):
 if aa>bb or cc>dd:continue
 a,b=Interval(aa,bb),Interval(cc,dd)
 c=a*b
 for x,y in product((a.lo,a.hi),(b.lo,b.hi)):assert c.lo<=x*y<=c.hi
 if cc*dd>0:
  c=a/b
  for x,y in product((a.lo,a.hi),(b.lo,b.hi)):assert c.lo<=x/y<=c.hi
print('EXACT CORNER interval multiplication/division fuzz PASS')
# Additional current-schema weaknesses, actual acceptance (not used by original fixtures).
bad_scope=replace(S,entropy_unit='J/K unconverted',observable_units=(('F','not-energy'),('x','unitless'),('y','unitless')))
assert affine_observable(replace(E,scope=bad_scope),replace(A,scope=bad_scope),replace(U,point=Point(bad_scope,1,1))).value==F(1,2)
print('HARDENING: internally inconsistent entropy/F units accepted; currently treated as caller assumptions')
assert type(qdown(F(1,3),-1)) is float
assert type(qup(F(1,3),-1)) is float
print('HARDENING: negative rounding grid yields Python float, direct public helper should reject')
# Hidden semantic assumption: 'all' means unrestricted Gibbs equilibrium, not arbitrary density matrix, for derived bounds.
assert affine_observable(E,A,U).state_class=='all'
print('HARDENING: equilibrium-vs-arbitrary-state quantifier not typed; docs must remain explicit')
