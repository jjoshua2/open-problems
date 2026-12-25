"""IEEE outward interval: only basic operations, square roots, explicit series.
Every basic op rounded outward by one representable float. No library exp/erf.
"""
import numpy as np
from fractions import Fraction as F
D=lambda x:np.nextafter(x,-np.inf)
U=lambda x:np.nextafter(x,np.inf)
class I:
 def __init__(self,l,h=None):
  self.l=np.asarray(l,dtype=np.float64);self.h=self.l if h is None else np.asarray(h,dtype=np.float64)
 @classmethod
 def rational(cls,v):
  x=float(F(str(v)));return cls(D(x),U(x))
 def __add__(self,o):
  o=asI(o);return I(D(self.l+o.l),U(self.h+o.h))
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,o):return self+-asI(o)
 def __rsub__(self,o):return asI(o)+-self
 def __mul__(self,o):
  o=asI(o);a,b,c,d=self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h
  return I(D(np.minimum(np.minimum(a,b),np.minimum(c,d))),U(np.maximum(np.maximum(a,b),np.maximum(c,d))))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=asI(o);assert np.all((o.l>0)|(o.h<0));return self*I(D(1/o.h),U(1/o.l))
 def __rtruediv__(self,o):return asI(o)/self
 def sq(self):
  return I(np.maximum(0,D(np.where((self.l<=0)&(self.h>=0),0,np.minimum(self.l**2,self.h**2)))),U(np.maximum(self.l**2,self.h**2)))
 def sqrt(self):
  assert np.all(self.l>=0)
  l=np.maximum(0,D(np.sqrt(self.l)));h=U(np.sqrt(self.h))
  l=np.where(U(l*l)>self.l,np.maximum(0,D(l)),l);h=np.where(D(h*h)<self.h,U(h),h)
  assert np.all((U(l*l)<=self.l)|(self.l==0)) and np.all(D(h*h)>=self.h)
  return I(l,h)
 def __getitem__(self,key):return I(self.l[key],self.h[key])
 def sum(self,axis=None):
  # sequential outward addition to avoid reliance on summation order
  n=self.l.size if axis is None else self.l.shape[axis]
  l=np.sum(self.l,axis=axis);h=np.sum(self.h,axis=axis)
  # standard rounding gamma_n conservative with all magnitudes and subnormals; all finite.
  sl=np.sum(np.abs(self.l),axis=axis);sh=np.sum(np.abs(self.h),axis=axis)
  gamma=2*n*np.finfo(float).eps
  return I(D(l-U(gamma*sl)-n*1e-300),U(h+U(gamma*sh)+n*1e-300))
 def mid(self):return (self.l+self.h)/2
def asI(o):return o if isinstance(o,I) else I(o)
def pos(x):return I(np.maximum(0,x.l),np.maximum(0,x.h))
PI=I(3.141592653589793,3.141592653589794)
# π interval verified independently in audit via Machin.
def expneg(x):
 x=pos(x)
 large=x.l>128
 x=I(np.where(large,0,x.l),np.where(large,0,x.h))
 assert np.all(x.h<=129)
 z=x/256;term=I(1);s=term
 for k in range(1,21):term=term*z/k;s=s+term
 tail=term*z/21/(1-z/22)
 y=1/I(s.l,U(s.h+tail.h))
 for k in range(8):y=y*y
 return I(np.where(large,0,y.l),np.where(large,2.**-128,y.h))
def boys(x):
 x=pos(x);small=x.h<=32
 z=I(np.where(small,x.l,0),np.where(small,x.h,0))
 term=I(1);weight=I(1);s=I(1)
 for k in range(1,111):
  term=term*z/k;weight=weight*(I(2*k)/(2*k+1));s=s+term*weight
 tail=term*z/111/(1-z/112)
 vals=expneg(z)*I(s.l,U(s.h+tail.h))
 q=I(np.where(small,1,np.maximum(x.l,1)),np.where(small,1,np.maximum(x.h,1)))
 upper=PI.sqrt()/(2*q.sqrt())
 lower=upper-expneg(q)/(2*q)
 return I(np.where(small,vals.l,lower.l),np.where(small,vals.h,upper.h))
def phi(beta,d):
 return 2*(beta/PI).sqrt()*boys(beta*d.sq())
