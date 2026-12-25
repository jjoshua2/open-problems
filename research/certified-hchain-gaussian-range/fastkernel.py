"""Analytic positive series, with deliberately conservative binary64 error margins.
IEEE elementary arithmetic only; independent interval implementation ival.py.
"""
import numpy as np
from math import factorial
from fractions import Fraction as F
from ival import I,PI,D,U,pos
assert F(1,2)**21/factorial(21)/(1-F(1,44))<F(1,10**24)
assert F(32**111,factorial(111))/(1-F(32,112))<F(1,10**13)
MARGIN=2e-10
def exp_scalar(x):
 x=np.maximum(x,0);small=x<=128
 z=np.where(small,x/256,0);term=np.ones_like(z);s=term.copy()
 for k in range(1,21):
  term=term*z/k;s=s+term
 y=1/s
 for j in range(8):y=y*y
 return np.where(small,y,0)
def expneg(x):
 x=pos(x);l=exp_scalar(x.h);h=exp_scalar(x.l)
 lo=np.maximum(0,D(l*(1-MARGIN)));hi=U(h*(1+MARGIN))
 hi=np.where(x.l>128,2.**-128,hi)
 return I(lo,hi)
def boys_scalar(x):
 x=np.maximum(x,0);s=np.empty_like(x);mask=x<=32;z=x[mask]
 term=np.ones_like(z);q=term.copy();w=1.
 for k in range(1,111):
  term=term*z/k;w*=2*k/(2*k+1);q=q+term*w
 s[mask]=q*exp_scalar(z)
 z=x[~mask];s[~mask]=np.sqrt(3.141592653589793)/(2*np.sqrt(z))
 return s
def boys(x):
 x=pos(x);lo=boys_scalar(x.h);hi=boys_scalar(x.l)
 # absolute tail 1e-13 of small positive series; large-x tail e^-32/(2*32)<2^-32/(64) < 4e-12.
 # relative rounding bound is far greater than path count gamma_1000 (and exp's gamma_~25000).
 return I(np.maximum(0,D(lo*(1-4e-10)-4.1e-12)),U(hi*(1+4e-10)+4.1e-12))
def phi(beta,d):return 2*(beta/PI).sqrt()*boys(beta*d.sq())
