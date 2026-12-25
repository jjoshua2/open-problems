# Independent outward interval kernel with alternating Boys series, no fast approximate margins.
import numpy as np
from ival import I,PI,D,U,pos,expneg
def boys(x):
 x=pos(x);small=x.h<=12
 # Evaluate only selected entries to keep exact interval work bounded.
 l=np.empty_like(x.l);h=np.empty_like(x.h)
 if np.any(small):
  z=I(x.l[small],x.h[small]);term=I(np.ones_like(z.l));s=term
  for k in range(1,81):
   term=term*(-z)/k;s=s+term/(2*k+1)
  nxt=term*z/81/163
  l[small]=D(s.l-nxt.h);h[small]=s.h
 if np.any(~small):
  z=I(x.l[~small],x.h[~small]);y=PI.sqrt()/(2*z.sqrt());tail=expneg(z)/(2*z)
  l[~small]=D(y.l-tail.h);h[~small]=y.h
 return I(np.maximum(0,l),h)
def phi(beta,d):return 2*(beta/PI).sqrt()*boys(beta*d.sq())
