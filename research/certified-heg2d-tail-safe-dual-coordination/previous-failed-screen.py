import numpy as np
from scipy.special import eval_laguerre,erfcx
from scipy.optimize import linprog
from math import pi,sqrt
import json
u0=np.array([a/b for a,b in zip([26777337189,-25565281339,75919456097,-15071232209,19113949043,-12106331217,5746234441,-40968603501,1432214373,-898403257],[1000000000000,5000000000000,100000000000000,100000000000000,1000000000000000,500000000000000,500000000000000,10000000000000000,1250000000000000,3125000000000000])])
# verify source rate
cstar=1.106102586708
s0=2/sqrt(pi)-sum(u0)-cstar
print('source slack',s0)
A=sqrt(2*pi/sqrt(3))
def basis(y,K): return np.array([eval_laguerre(2*j+1,2*y)for j in range(K)]).T
Y=np.unique(np.r_[np.arange(.001,60,.015),np.arange(60,200,.25),np.geomspace(.0001,200,1000)])
rows=[]
for K in (10,12):
 u=np.r_[u0,np.zeros(K-10)];L=basis(Y,K);F=erfcx(np.sqrt(Y))/np.sqrt(Y)
 # constraint to preserve positive safety: exact later, not certified now.
 margin=2e-6*F;scale=1e-6
 W=F+L@u
 A0=-L*scale;B0=W-margin
 # scale rows using largest coefficient but keep reasonable LP tolerance.
 norm=np.maximum(np.max(np.abs(A0),axis=1),1e-10);A0=A0/norm[:,None];B0=B0/norm
 for target in ('core','gap'):
  yy=(np.linspace(.3,.976,350)*A)**2 if target=='core' else (np.linspace(1.15,1.55,350)*A)**2
  ll=basis(yy,K);ff=erfcx(np.sqrt(yy))/np.sqrt(yy)
  ww=np.exp(-yy)*(ff+ll@u)
  Lw=np.exp(-yy)[:,None]*ll
  base=min(ww)
  for budget in (0.60e-6,0.66e-6,0.75e-6,1e-6,1.5e-6):
   # z as minimum in units of source min. Normalize all target constraints.
   An=np.r_[np.c_[A0,np.zeros(len(Y))],np.c_[-scale*Lw/base,np.ones(len(yy))]]
   Bn=np.r_[B0,ww/base]
   eq=np.r_[np.ones(K),0][None,:];rhs=[(s0-budget)/scale]
   obj=np.r_[np.zeros(K),-1.]
   # high degree sign and moderate trust region, source zero tails allow only negative last.
   bds=[(-250,250)]*K+[(None,None)]
   bds[-2]=(-250,min(250,(-1e-13-u[-1])/scale))
   ans=linprog(obj,A_ub=An,b_ub=Bn,A_eq=eq,b_eq=rhs,bounds=bds,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
   if not ans.success: print('FAIL',K,target,budget,ans.message);continue
   ut=u+scale*ans.x[:-1]
   gain=ans.x[-1]*s0/budget
   # screening dense independent grid
   Z=np.unique(np.r_[np.arange(.0001,80,.003),np.geomspace(.00001,500,15000)])
   f=erfcx(np.sqrt(Z))/np.sqrt(Z);h=basis(Z,K)@ut
   relmin=np.min((f+h)/f)
   print(K,target,budget,'relative gain',gain,'min rel',relmin,flush=True)
   rows.append(dict(K=K,target=target,budget=budget,gain=gain,minrel=relmin,u=[format(v,'.17g')for v in ut]))
print('RESULT',json.dumps(rows))
