"""Independent slow directed interval higher Boys moments; no numerical heuristic tail."""
from ival_ld import I,PI,expneg,pos,U
import numpy as np
def boys(x,m):
 x=pos(x);small=x.h<=32
 z=I(np.where(small,x.l,0),np.where(small,x.h,0))
 term=I(1);weight=I(1)/(2*m+1);s=term*weight
 for j in range(1,111):
  term=term*z/j;weight=weight*(I(2*j)/(2*m+2*j+1));s=s+term*weight
 tail=term*z/111/(1-z/112)
 vals=expneg(z)*I(s.l,U(s.h+tail.h))
 y=I(np.where(small,1,x.l),np.where(small,1,x.h))
 full=PI.sqrt()/(2*y.sqrt());et=expneg(y)/(2*y);tail=I(0,et.h)
 for j in range(1,m+1):
  full=full*(2*j-1)/(2*y);tail=et+(2*j-1)*tail/(2*y)
 large=I(np.maximum(0,(full-tail).l),full.h)
 return I(np.where(small,vals.l,large.l),np.where(small,vals.h,large.h))
