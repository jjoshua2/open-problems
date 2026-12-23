import numpy as np, json, itertools
# archived best weights (BACKLOG O-16); assignment pol<bal inferred from V-052 losses
data=[(10,1,.055),(10,0,.352),(20,1,.391),(20,0,1.0),(30,1,1.0),(30,0,1.0)]
# cap w=1 as >=0.95 censored; fit logistic in x=ln(rs/10), zeta
from scipy.optimize import minimize
def fit(pts,model):
 def loss(p):
  s=0
  for rs,z,w in pts:
   x=np.log(rs/10)
   if model=='logistic': pred=1/(1+np.exp(-(p[0]*x+p[1]*z+p[2])))
   elif model=='power': pred=min(1,max(0,p[0]*(rs/10)**p[1]*(1-p[2]*z)))
   elif model=='hill': pred=1/(1+(p[0]*(1+p[1]*z)/rs)**p[2])
   s+=(pred-min(w,.97))**2
  return s
 r=minimize(loss,[2,-1,-1],method='Nelder-Mead')
 return r.x, np.sqrt(r.fun/len(pts))
for model in ['logistic','power','hill']:
 p,rmse=fit(data,model)
 def pred(rs,z):
  x=np.log(rs/10)
  if model=='logistic': return 1/(1+np.exp(-(p[0]*x+p[1]*z+p[2])))
  if model=='power': return min(1,max(0,p[0]*(rs/10)**p[1]*(1-p[2]*z)))
  return 1/(1+(p[0]*(1+p[1]*z)/rs)**p[2])
 loo=[]
 for i in range(len(data)):
  pp,_=fit(data[:i]+data[i+1:],model)
  # quick pred with pp via closure hack: refit pred inline
  rs,z,w=data[i]; x=np.log(rs/10)
  if model=='logistic': pr=1/(1+np.exp(-(pp[0]*x+pp[1]*z+pp[2])))
  elif model=='power': pr=min(1,max(0,pp[0]*(rs/10)**pp[1]*(1-pp[2]*z)))
  else: pr=1/(1+(pp[0]*(1+pp[1]*z)/rs)**pp[2])
  loo.append(abs(pr-min(w,.97)))
 print(model,"params",np.round(p,3),"rmse",round(rmse,3),"LOOmax",round(max(loo),3),
       "pred15/25/40 pol",[round(pred(r,1),3) for r in (15,25,40)],
       "bal",[round(pred(r,0),3) for r in (15,25,40)],
       "fitpts",[round(pred(r,z),3) for r,z,w in data])
