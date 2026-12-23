import numpy as np
from scipy.optimize import minimize
data=[(10,1,.055),(10,0,.352),(20,1,.391),(20,0,1.0),(30,1,1.0),(30,0,1.0)]
def make(model,p):
 def pred(rs,z):
  if model=='linlog': return float(np.clip(p[0]*np.log(rs/10)+p[1]*z+p[2],0,1))
  if model=='hill': return 1/(1+((p[0]+p[1]*z)/rs)**p[2])  # p0,p1>0 scale
  if model=='logistic2': return 1/(1+np.exp(-(p[0]*np.log(rs/(10+10*z))+p[1]))) # spin shifts scale
 return pred
bounds={'linlog':[(0,3),(-1,0),(-1,1)],'hill':[(1,40),(0,40),(.1,5)],'logistic2':[(0,10),(-5,5)]}
for model in bounds:
 def fit(pts):
  r=minimize(lambda p:sum((make(model,p)(rs,z)-min(w,.97))**2 for rs,z,w in pts),[1,-.3,.3][:len(bounds[model])] if model!='hill' else [15,10,2],bounds=bounds[model],method='L-BFGS-B')
  return r.x
 p=fit(data); pred=make(model,p)
 loo=[abs(make(model,fit(data[:i]+data[i+1:]))(data[i][0],data[i][1])-min(data[i][2],.97)) for i in range(6)]
 print(model,np.round(p,3),"rmse",round(np.sqrt(np.mean([(pred(r,z)-min(w,.97))**2 for r,z,w in data])),3),
 "LOO",np.round(loo,3),"pred pol15/25/40",[round(pred(r,1),3) for r in (15,25,40)],"bal",[round(pred(r,0),3) for r in (15,25,40)])
