"""One frozen target, direct bundled HiGHS IPM. No fallback or retry."""
import numpy as np
from scipy.optimize._highspy import _core as hcore
from scipy.sparse import csr_matrix
from fractions import Fraction as F
import os,time,json,resource,re,sys
NENERGY=57; NAUX=7285; NVAR=NENERGY+NAUX+1; HROWS=54964; NROW=HROWS+2*NAUX
start=time.monotonic(); ok=hcore.HighsStatus.kOk
inds=np.fromfile('csr-ind.bin',dtype='<i4')
vals=np.fromfile('csr-val.bin',dtype='<i4')
ptr=np.fromfile('csr-ptr.bin',dtype='<i4')
assert len(inds)==len(vals)==int(ptr[-1])==5995992 and len(ptr)==NROW+1
assert np.min(inds)>=0 and np.max(inds)<NVAR and np.all(np.diff(ptr)>0)
A=csr_matrix((vals.astype(np.float64)/180,inds,ptr),shape=(NROW,NVAR))
assert A.has_sorted_indices
del inds,vals,ptr
A=A.tocsc(); assert A.nnz==5995992
cost=np.zeros(NVAR);cost[-1]=-1
lower=np.zeros(NVAR);lower[:NENERGY]=2**-30;lower[0]=1.;lower[-1]=-np.inf
upper=np.full(NVAR,np.inf);upper[:NENERGY]=2**20;upper[0]=1.
h=hcore._Highs()
options={'solver':'ipm','run_crossover':'off','simplex_iteration_limit':0,'presolve':'on','primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8,'ipm_optimality_tolerance':1e-9,'threads':2,'output_flag':True,'log_to_console':True}
deadline=float(os.environ['DEADLINE_MONOTONIC'])
limit=deadline-time.monotonic()-90; assert limit>0
options['time_limit']=limit
for key,val in options.items():
 assert h.setOptionValue(key,val)==ok,(key,val)
 assert h.getOptionValue(key)==(ok,val),(key,h.getOptionValue(key))
print('option readbacks',options,flush=True)
fallback=[]
pat=re.compile(r'clean up with simplex|Using EKK|dual[- ]simplex|primal[- ]simplex|Starting crossover|Running crossover as requested',re.I)
def cb(kind,msg,out,inp,user):
 # Callback logging may replace console output, depending on native binding.
 if int(kind)==int(hcore.cb.kCallbackLogging):
  print(str(msg),end='' if str(msg).endswith('\n') else '\n',flush=True)
 if int(kind)==int(hcore.cb.kCallbackSimplexInterrupt) or pat.search(str(msg)):
  # Logging callbacks have inp=None and unrelated, uninitialized output fields.
  # The dedicated simplex callback and post-run counters enforce actual method.
  fallback.append([int(kind),str(msg)])
  if inp is not None:inp.user_interrupt=True
  print('FORBIDDEN_FALLBACK_INTERRUPT',fallback[-1],flush=True)
assert h.setCallback(cb,None)==ok
assert h.startCallback(hcore.cb.kCallbackLogging)==ok
assert h.startCallback(hcore.cb.kCallbackSimplexInterrupt)==ok
lp=hcore.HighsLp();lp.num_col_=NVAR;lp.num_row_=NROW
lp.col_cost_=cost;lp.col_lower_=lower;lp.col_upper_=upper
lp.row_lower_=np.full(NROW,-np.inf);lp.row_upper_=np.zeros(NROW)
lp.a_matrix_.num_col_=NVAR;lp.a_matrix_.num_row_=NROW
lp.a_matrix_.format_=hcore.MatrixFormat.kColwise
lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data
del A
assert h.passModel(lp)==ok
del lp
print('sole IPM shape',NROW,NVAR,'nnz',5995992,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
r=h.run()
info=h.getInfo();status=h.getModelStatus()
counters={k:int(getattr(info,k)) for k in ['ipm_iteration_count','simplex_iteration_count','crossover_iteration_count']}
readbacks={key:str(h.getOptionValue(key)) for key in options}
guard=not fallback and counters['ipm_iteration_count']>0 and counters['simplex_iteration_count']==0 and counters['crossover_iteration_count']==0 and all(h.getOptionValue(key)==(ok,val) for key,val in options.items())
out={'run_status':str(r),'model_status':str(status),'model_message':h.modelStatusToString(status),'counters':counters,'fallback':fallback,'options':readbacks,'guard':guard,'seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
s=h.getSolution()
x=np.asarray(s.col_value)
out.update(value_valid=bool(s.value_valid),dual_valid=bool(s.dual_valid),col_length=x.size,finite=bool(np.all(np.isfinite(x))))
if guard and x.size==NVAR and np.all(np.isfinite(x)):
 out['gamma']=float(x[-1]);out['min_c']=float(np.min(x[:NENERGY]));out['max_c']=float(np.max(x[:NENERGY]))
 np.asarray(x,dtype='<f8').tofile('lp-frozen.bin')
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
if not guard or x.size!=NVAR or not np.all(np.isfinite(x)):sys.exit(1)
