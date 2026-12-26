import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit
from math import pi
T0=(9*pi/32)**(2/3)/2;n=3/(32*pi)
for tau in [.85,1.15,1]:
 T=T0*tau
 mu=brentq(lambda x:quad(lambda k:k*k*expit((x-k*k/2)/T),0,18)[0]/pi**2-n,-5,5)
 print(tau,format(mu,'.9f'))
