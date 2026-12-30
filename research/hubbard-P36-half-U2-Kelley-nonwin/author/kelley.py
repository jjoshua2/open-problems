"""One prelocked exact separation test; no unapproved target/profile/solver change."""
import os,time,json,resource,re,sys,hashlib,subprocess,pathlib
import numpy as np
from scipy.optimize._highspy import _core as hc
from scipy.sparse import csc_matrix
from fractions import Fraction as F
ok=hc.HighsStatus.kOk; start=time.monotonic()
deadline=float(os.environ['DEADLINE_MONOTONIC'])
pat=re.compile(r'IPX model|IPX version|Interior point solve|Running crossover as requested|Starting crossover|Using EKK primal simplex|primal simplex solver',re.I)
def digest(path):return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()
def dump(obj,path):pathlib.Path(path).write_text(json.dumps(obj,indent=2)+'\n')
def quant(v):
 f=F.from_float(float(v))*2**40;a=abs(f);n=a.numerator//a.denominator
 if 2*(a.numerator%a.denominator)>=a.denominator:n+=1
 return n if f>=0 else -n
def read_provenance(path):
 lines=[]
 for line in pathlib.Path(path).read_text().splitlines():
  t=line.split('\t');assert len(t)==60
  E,h,w=t[:3];b=tuple(map(int,t[3:]))
  assert len(b)==57 and max(map(abs,b))<2**20
  lines.append((int(E),int(h),w,b))
 return lines
def save_master(cuts,path):
 pathlib.Path(path).write_text(''.join(' '.join(map(str,row))+'\n' for row in cuts))
def solve(cuts,prefix):
 limit=deadline-time.monotonic()-90
 if limit<=0:raise RuntimeError('wall cap before next solver')
 raw=np.asarray(cuts,dtype=np.int64);n=len(cuts)
 assert raw.shape==(n,57) and 57<=n<=14193
 A=np.empty((n,57));A[:,:56]=-raw[:,1:]/180.;A[:,-1]=1.
 row_upper=raw[:,0]/180.;A=csc_matrix(A)
 assert A.nnz<=n*57
 cost=np.zeros(57);cost[-1]=-1
 lower=np.full(57,2**-30);lower[-1]=-np.inf
 upper=np.full(57,2**20,dtype=float);upper[-1]=np.inf
 h=hc._Highs()
 options={'solver':'simplex','simplex_strategy':1,'presolve':'off','ipm_iteration_limit':0,'run_crossover':'off','threads':2,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8,'time_limit':limit,'output_flag':True,'log_to_console':True}
 for k,v in options.items():
  assert h.setOptionValue(k,v)==ok,(k,v)
  assert h.getOptionValue(k)==(ok,v),(k,h.getOptionValue(k))
 fallback=[]
 log=open(prefix+'-solver.log','w',buffering=1)
 def cb(kind,msg,out,inp,user):
  if int(kind)==int(hc.cb.kCallbackLogging):log.write(str(msg)+('' if str(msg).endswith('\n') else '\n'))
  if int(kind)==int(hc.cb.kCallbackIpmInterrupt) or pat.search(str(msg)):
   fallback.append([int(kind),str(msg)])
   log.write('FORBIDDEN_METHOD_INTERRUPT '+repr(fallback[-1])+'\n')
   if inp is not None:inp.user_interrupt=True
 assert h.setCallback(cb,None)==ok
 assert h.startCallback(hc.cb.kCallbackLogging)==ok
 assert h.startCallback(hc.cb.kCallbackIpmInterrupt)==ok
 lp=hc.HighsLp();lp.num_col_=57;lp.num_row_=n
 lp.col_cost_=cost;lp.col_lower_=lower;lp.col_upper_=upper
 lp.row_lower_=np.full(n,-np.inf);lp.row_upper_=row_upper
 lp.a_matrix_.num_col_=57;lp.a_matrix_.num_row_=n;lp.a_matrix_.format_=hc.MatrixFormat.kColwise
 lp.a_matrix_.start_=A.indptr;lp.a_matrix_.index_=A.indices;lp.a_matrix_.value_=A.data
 nnz=A.nnz;del A
 assert h.passModel(lp)==ok;del lp
 run_start=time.monotonic();s=h.run()
 info=h.getInfo();status=h.getModelStatus()
 counters={k:int(getattr(info,k)) for k in ['simplex_iteration_count','ipm_iteration_count','crossover_iteration_count']}
 solution=h.getSolution();x=np.asarray(solution.col_value)
 log.flush()
 sl=pathlib.Path(prefix+'-solver.log').read_text()
 guard=not fallback and not pat.search(sl) and counters['ipm_iteration_count']==0 and counters['crossover_iteration_count']==0 and all(h.getOptionValue(k)==(ok,v) for k,v in options.items()) and (counters['simplex_iteration_count']==0 or bool(re.search(r'Using EKK dual simplex solver',sl,re.I)))
 receipt=dict(shape=[n,57],nnz=nnz,options=options,counters=counters,fallback=fallback,guard=guard,run_status=str(s),model_status=str(status),message=h.modelStatusToString(status),value_valid=bool(solution.value_valid),dual_valid=bool(solution.dual_valid),length=x.size,finite=bool(np.all(np.isfinite(x))),seconds=time.monotonic()-run_start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
 if x.size==57 and np.all(np.isfinite(x)): # preserve all returned vectors even for failed gates; do not score unless valid
  np.asarray(x,dtype='<f8').tofile(prefix+'-native.bin')
  receipt.update(gamma=float(x[-1]),min_c=float(np.min(x[:-1])),max_c=float(np.max(x[:-1])),native_sha=digest(prefix+'-native.bin'))
 dump(receipt,prefix+'-receipt.json')
 log.close()
 if not guard or status!=hc.HighsModelStatus.kOptimal or x.size!=57 or not np.all(np.isfinite(x)):raise RuntimeError('master method/status/vector gate')
 return x,receipt
def main():
 initial=read_provenance('initial.tsv');assert len(initial)==57 and [a[0] for a in initial]==list(range(-28,29))
 cuts=[x[3] for x in initial];assert len(set(cuts))==57
 result={'status':'BLOCKER','summary':[]}
 try:
  for k in range(1,33):
   prefix=f'iter{k:02d}'
   save_master(cuts,prefix+'-master.tsv');master_sha=digest(prefix+'-master.tsv')
   x,receipt=solve(cuts,prefix)
   q=[2**40]+[quant(v) for v in x[:-1]]
   pathlib.Path(prefix+'-q.txt').write_text('\n'.join(map(str,q))+'\n')
   if not all(2**10<=v<=2**60 for v in q):raise RuntimeError('dyadic profile bounds')
   with open(prefix+'-separate.log','w') as log:
    subprocess.run(['./separator','separate',prefix+'-q.txt',prefix+'-master.tsv',prefix+'-cuts.tsv',prefix+'-rows.tsv'],stdout=log,stderr=subprocess.STDOUT,check=True)
   sep=pathlib.Path(prefix+'-separate.log').read_text()
   m=re.search(r'EXACT rows (\d+) positive_bounds (\d+) motif_terms (\d+) min (-?\d+) max (-?\d+) negative (\d+) zero (\d+) argmin (\d+) added (\d+)',sep)
   assert m and int(m[1])==54964 and int(m[2])==1 and int(m[3])==8840930
   negative=int(m[6]);added=int(m[9])
   summary={'iteration':k,'master_rows':len(cuts),'master_sha':master_sha,'gamma':receipt['gamma'],'q_sha':digest(prefix+'-q.txt'),'min_margin':m[4],'max_margin':m[5],'negative':negative,'zero':int(m[7]),'argmin':int(m[8]),'added':added,'cuts_sha':digest(prefix+'-cuts.tsv'),'all_rows_sha':digest(prefix+'-rows.tsv')}
   result['summary'].append(summary);dump(result,'result.json');print(summary,flush=True)
   if negative==0:
    assert added==0 and 'EXACT FULL PASS' in sep
    pathlib.Path('q.txt').write_bytes(pathlib.Path(prefix+'-q.txt').read_bytes())
    with open('exact.log','w') as log:subprocess.run(['./envelope','exact'],stdout=log,stderr=subprocess.STDOUT,check=True)
    assert 'EXACT FULL PASS' in pathlib.Path('exact.log').read_text()
    result['status']='AUTHOR_EXACT_PASS';break
   if k==32:result['status']='SCOPED_NONWIN_ITERATION_CAP';break
   if added==0:result['status']='SCOPED_NONWIN_DUPLICATE_STALL';break
   new=read_provenance(prefix+'-cuts.tsv');assert len(new)==added and added<=456
   assert all(sum(x[0]==E for x in new)<=8 for E in range(-28,29))
   cuts+= [x[3] for x in new];assert len(set(cuts))==len(cuts)
 except Exception as e:
  result['status']='SCOPED_BLOCKER';result['exception']=repr(e);dump(result,'result.json');raise
 finally:
  result['seconds']=time.monotonic()-start;dump(result,'result.json')
 print(result['status'],flush=True)
main()
