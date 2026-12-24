import numpy as np,json,glob,math
from scipy.optimize import minimize, minimize_scalar
from fractions import Fraction as Q
from pathlib import Path
prior=json.load(open('prior.json'));meta=json.load(open('metadata.json'))['instances'];out=[]
for fn in sorted(glob.glob('profiles_27_27_*.npz')):
 d=np.load(fn); N=int(d['N']);Nup=int(d['Nup']);Ndn=N-Nup;p=str(d['stretch']);r=d['radii'];B=d['B'];T=d['T'];C=d['C'];CT=float(d['CT']);cnt=d['counts'];m=len(r);sectors=[x for x in (Nup,Ndn) if x]
 M=np.array([[1.5/max(a,b)-.3*min(a,b)**2/max(a,b)**3 for b in r] for a in r]);bg=.3*r*r
 assert np.linalg.eigvalsh(M).min()>-1e-9
 cache={}
 def fill(L):
  order=np.argsort(L);cs=np.cumsum(cnt[order]);occup=np.zeros(len(L))
  for n in sectors:
   end=np.searchsorted(cs,n,side='left')
   take=np.minimum(cnt[order[:end+1]],n-np.r_[0,cs[:end]])
   assert int(take.sum())==n
   occup[order[:end+1]]+=take
  return occup/N
 for x in sorted((a for a in meta if a['n_sites']==N and a['params']['N_up']==Nup and a['instance_id'] in prior and a['params']['rs'] in (1,2)),key=lambda a:a['params']['rs']):
  rs=float(x['params']['rs']);id=x['instance_id']; prev=float(Q(prior[id]['lower_rational']))
  last=None;best=None
  def ev(b,w):
   L=T/rs**2+(b*(w@B)+b*b*C)/rs
   fillv=fill(L)
   E=fillv@L-(b*b*CT+.5*w@M@w+bg@w)/rs
   grad=(b*(B@fillv)-M@w-bg)/rs
   return -E,-grad
  def opt(b):
   global last,best
   b=float(b);initial=np.zeros(m);initial[np.argmin(abs(r-min(1,max(.1,.45+.025*rs))))]=1
   if last is not None:initial=last
   sol=minimize(lambda w:ev(b,w),initial,jac=True,bounds=[(0,1)]*m,constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(m)},method='SLSQP',options={'maxiter':90,'ftol':1e-13})
   w=np.maximum(sol.x,0);w/=w.sum();last=w
   val=-ev(b,w)[0]
   if best is None or val>best[0]:best=(val,b,w.copy(),sol.success)
   return -val
  # logarithmic outer search, followed by bounded local search around best grid point
  grid=np.geomspace(.025,2.0,22)
  for b in grid:opt(b)
  i=int(np.argmin(abs(grid-best[1])));lo=grid[max(0,i-1)];hi=grid[min(len(grid)-1,i+1)]
  if hi>lo:minimize_scalar(opt,bounds=(lo,hi),method='bounded',options={'xatol':.0002,'maxiter':15})
  v,b,w,ok=best
  D=10**7;t=np.floor(w*D).astype(int);left=D-int(t.sum());t[np.argsort(w*D-t)[-left:]]+=1 if left else 0
  assert t.sum()==D and np.all(t>=0)
  density=[(str(Q(str(float(a))).limit_denominator(10000)),str(Q(int(j),D))) for a,j in zip(r,t) if j]
  result={'id':id,'N':N,'Nup':Nup,'stretch':p,'rs':str(x['params']['rs']),'b':str(Q(round(b*10000),10000)),'density':density,'numerical_candidate':v,'prior':prev,'gain':v-prev,'status':'numerical candidate only; no proof until replay'}
  print(json.dumps(result),flush=True);out.append(result)
Path('numerical_candidates.json').write_text(json.dumps(out,indent=2)+'\n')
