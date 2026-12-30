"""Sole dual-only proposal, no primal profile. Exact box bound independent of solver."""
import os,time,json,resource,re,sys,hashlib
import numpy as np
from scipy.optimize._highspy import _core as hc
from scipy.sparse import csc_matrix
from fractions import Fraction as F
from pathlib import Path
start=time.monotonic();deadline=float(os.environ['DEADLINE_MONOTONIC'])
ok=hc.HighsStatus.kOk
digest=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert digest('master.tsv')=='267eb96bf2f81ba9a16e0cbb0891aa7958db528464b91c5c280a0d7333ab2e2e'
B=[list(map(int,line.split())) for line in Path('master.tsv').read_text().splitlines()]
assert len(B)==1277 and all(len(row)==57 and max(map(abs,row))<2**20 for row in B)
m=1277;n=m+56
b=np.asarray(B,dtype=np.int64)
lo=2**-30;hi=2**20
A=np.zeros((57,n),dtype=float)
A[0,:m]=1.
A[1:,:m]=b[:,1:].T/180.
A[1:,m:]=-np.eye(56)
A=csc_matrix(A);nnz=A.nnz
c=np.empty(n,dtype=float)
c[:m]=(b[:,0]+lo*np.sum(b[:,1:],axis=1,dtype=np.int64))/180.
c[m:]=hi-lo
lower=np.zeros(n,dtype=float);upper=np.full(n,np.inf,dtype=float);upper[:m]=1.
rl=np.full(57,-np.inf);ru=np.zeros(57,dtype=float);rl[0]=ru[0]=1.
h=hc._Highs()
limit=deadline-time.monotonic()-45;assert limit>0
opts={'solver':'simplex','simplex_strategy':1,'presolve':'off','ipm_iteration_limit':0,'run_crossover':'off','threads':1,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8,'time_limit':limit,'output_flag':True,'log_to_console':True}
for k,v in opts.items():
 assert h.setOptionValue(k,v)==ok,(k,v)
 assert h.getOptionValue(k)==(ok,v),(k,h.getOptionValue(k))
pat=re.compile(r'IPX model|IPX version|Interior point solve|Running crossover as requested|Starting crossover|Using EKK primal simplex|primal simplex solver',re.I)
fallback=[]
log=open('solver.log','w',buffering=1)
def cb(kind,msg,out,inp,user):
 if int(kind)==int(hc.cb.kCallbackLogging):log.write(str(msg)+('' if str(msg).endswith('\n') else '\n'))
 if int(kind)==int(hc.cb.kCallbackIpmInterrupt) or pat.search(str(msg)):
  fallback.append([int(kind),str(msg)])
  log.write('FORBIDDEN_METHOD_INTERRUPT '+repr(fallback[-1])+'\n')
  if inp is not None:inp.user_interrupt=True
assert h.setCallback(cb,None)==ok
assert h.startCallback(hc.cb.kCallbackLogging)==ok
assert h.startCallback(hc.cb.kCallbackIpmInterrupt)==ok
lp=hc.HighsLp();lp.num_col_=n;lp.num_row_=57
lp.col_cost_=c;lp.col_lower_=lower;lp.col_upper_=upper
lp.row_lower_=rl;lp.row_upper_=ru
lp.a_matrix_.num_col_=n;lp.a_matrix_.num_row_=57;lp.a_matrix_.format_=hc.MatrixFormat.kColwise
lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data
del A
assert h.passModel(lp)==ok;del lp
run_status=h.run()
info=h.getInfo();model_status=h.getModelStatus();sol=h.getSolution();x=np.asarray(sol.col_value)
counters={k:int(getattr(info,k)) for k in ['simplex_iteration_count','ipm_iteration_count','crossover_iteration_count']}
log.flush();sl=Path('solver.log').read_text()
guard=not fallback and not pat.search(sl) and counters['ipm_iteration_count']==0 and counters['crossover_iteration_count']==0 and all(h.getOptionValue(k)==(ok,v) for k,v in opts.items()) and (counters['simplex_iteration_count']==0 or bool(re.search(r'Using EKK dual simplex solver',sl,re.I)))
receipt=dict(shape=[57,n],nnz=nnz,options=opts,counters=counters,fallback=fallback,guard=guard,run_status=str(run_status),model_status=str(model_status),message=h.modelStatusToString(model_status),value_valid=bool(sol.value_valid),dual_valid=bool(sol.dual_valid),length=x.size,finite=bool(np.all(np.isfinite(x))),seconds=time.monotonic()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if x.size==n and np.all(np.isfinite(x)):
 np.asarray(x,dtype='<f8').tofile('native.bin')
 receipt.update(objective=float(c@x),lambda_min=float(np.min(x[:m])),lambda_max=float(np.max(x[:m])),lambda_sum=float(np.sum(x[:m])),native_sha=digest('native.bin'))
Path('solver-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');log.close()
assert guard and model_status==hc.HighsModelStatus.kOptimal and x.size==n and np.all(np.isfinite(x)), 'solver gate'
def quant(lam):
 f=F.from_float(max(float(lam),0.))*2**48;k,rem=divmod(f.numerator,f.denominator)
 if 2*rem>=f.denominator:k+=1
 return k
w=[quant(y) for y in x[:m]]
Path('weights.txt').write_text('\n'.join(map(str,w))+'\n')
assert len(w)==m and all(0<=v<=2**48 for v in w) and sum(w)>0
S=[sum(v*row[j] for v,row in zip(w,B)) for j in range(57)]
N=(2**30)*S[0]+sum(s for s in S[1:] if s<0)+(2**50)*sum(s for s in S[1:] if s>0)
D=180*2**30*sum(w);bound=F(N,D)
result={'status':'AUTHOR_EXACT_RESTRICTED_OBSTRUCTION' if N<0 else 'SCOPED_NONWIN','sumw':str(sum(w)),'nonzero_weights':sum(v>0 for v in w),'min_weight':str(min(w)),'max_weight':str(max(w)),'S':list(map(str,S)),'numerator':str(N),'denominator':str(D),'bound_fraction':str(bound),'bound_float_diagnostic':float(bound),'weights_sha':digest('weights.txt'),'seconds':time.monotonic()-start}
Path('exact-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2),flush=True)
