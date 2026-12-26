import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit
from math import pi
T=(9*pi/32)**(2/3)/2
for a in [.5,.6,.8,.9,1,1.1,1.2,1.5,2]:
 n=3/(32*pi*a**3)
 mu=brentq(lambda x:quad(lambda k:k*k*expit((x-k*k/2)/T),0,18)[0]/pi**2-n,-5,5)
 print(a,format(mu,'.9f'))
