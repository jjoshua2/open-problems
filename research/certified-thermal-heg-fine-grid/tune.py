import mix_run as m
from scipy.optimize import minimize
from fractions import Fraction as F
import numpy as np,json,time
q=[(.002,3),(.012,12),(.1,45)];z=[(.004,4),(.02,10)]
x0=np.array(m.LOWER);steps=np.array([.025,.013,.015,.035,.035,.007,.027]);best=-1e10;params=None;calls=0
m.MIX=[(F(1),F(1))]
def objective(x):
 global best,params,calls
 calls+=1
 if not (1.15<x[0]<1.75 and .5<x[1]<.9 and -.1<x[2]<.35 and .25<x[3]<1.25 and .3<x[4]<1.4 and .081<x[5]<.3 and .6<x[6]<1.15):return 10
 try:y=m.lower(tuple(x),q,z)
 except SystemExit:return 10
 if y>best:
  best=y;params=list(map(float,x));print(json.dumps({'calls':calls,'coarse_best':best,'par':params}),flush=True)
 return -y
simplex=np.vstack([x0,x0+np.diag(steps)])
r=minimize(objective,x0,method='Nelder-Mead',options={'maxfev':100,'initial_simplex':simplex,'xatol':1e-5,'fatol':1e-6})
print(json.dumps({'final_coarse_best':best,'parameters':params,'calls':calls}),flush=True)
