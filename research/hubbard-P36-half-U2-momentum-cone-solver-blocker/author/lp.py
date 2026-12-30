"""Sole prescribed sparse HiGHS-IPM candidate; exact verification is separate."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from fractions import Fraction as F
import os,sys,time,json,resource
NENERGY=57
NAUX=7285
NVAR=NENERGY+NAUX+1
HROWS=54964
start=time.monotonic()
inds=np.fromfile('csr-ind.bin',dtype='<i4')
vals=np.fromfile('csr-val.bin',dtype='<i4')
ptr=np.fromfile('csr-ptr.bin',dtype='<i4')
assert len(inds)==len(vals)==int(ptr[-1])<=6000000 and len(ptr)==HROWS+2*NAUX+1
assert np.min(inds)>=0 and np.max(inds)<NVAR and np.all(np.diff(ptr)>0)
A=csr_matrix((vals.astype(np.float64)/180,inds,ptr),shape=(len(ptr)-1,NVAR))
assert A.has_sorted_indices
del inds,vals,ptr
b=np.zeros(A.shape[0])
c=np.zeros(NVAR);c[-1]=-1
bounds=[(2**-30,2**20)]*NENERGY+[(0,None)]*NAUX+[(None,None)]
bounds[0]=(1.,1.)
deadline=float(os.environ['DEADLINE_MONOTONIC'])
limit=deadline-time.monotonic()-90
assert limit>0
print('sole IPM shape',A.shape,'nnz',A.nnz,'time limit',limit,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
res=linprog(c,A_ub=A,b_ub=b,bounds=bounds,method='highs-ipm',options={'presolve':True,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8,'ipm_optimality_tolerance':1e-9,'time_limit':limit,'disp':True,'threads':2})
out={'status':int(res.status),'message':str(res.message),'success':bool(res.success),'nit':int(res.nit),'seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
if res.x is not None:
 x=np.asarray(res.x)
 assert x.size==NVAR and np.all(np.isfinite(x))
 out['gamma']=float(x[-1]);out['min_c']=float(np.min(x[:NENERGY]));out['max_c']=float(np.max(x[:NENERGY]))
 np.asarray(x,dtype='<f8').tofile('lp-frozen.bin')
 # One exact nearest dyadic quantization, ties away, from the numeric output.
 q=[]
 for v in x[:NENERGY]:
  f=F.from_float(float(v))*2**40
  a=abs(f);n=a.numerator//a.denominator
  if 2*(a.numerator%a.denominator)>=a.denominator:n+=1
  q.append(n if f>=0 else -n)
 assert all(-(2**63)<n<2**63 for n in q)
 with open('q.txt','w') as f:f.write('\n'.join(map(str,q))+'\n')
 out['q_min']=min(q);out['q_max']=max(q)
json.dump(out,open('lp-receipt.json','w'),indent=2)
print(json.dumps(out,indent=2),flush=True)
