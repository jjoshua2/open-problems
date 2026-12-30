from pathlib import Path
from fractions import Fraction as F
import hashlib,struct,json,re,math
p=Path('/tmp/p36_cone_kelley')
def sha(a):return hashlib.sha256(a.read_bytes()).hexdigest()
res=json.loads((p/'result.json').read_text())
assert res['status']=='SCOPED_NONWIN_DUPLICATE_STALL' and len(res['summary'])==18
def quant(v):
 a=F.from_float(v)*2**40
 n,r=divmod(abs(a).numerator,a.denominator)
 n+=2*r>=a.denominator
 return -n if a<0 else n
badpat=re.compile(r'IPX model|IPX version|Interior point solve|Running crossover as requested|Starting crossover|Using EKK primal simplex|primal simplex solver|FORBIDDEN_METHOD_INTERRUPT',re.I)
allq=[];sumsi=0
for k,s in enumerate(res['summary'],1):
 prefix=f'iter{k:02d}'
 g=lambda name:p/f'{prefix}-{name}'
 r=json.loads(g('receipt.json').read_text())
 assert r['guard'] and r['fallback']==[] and r['run_status']=='HighsStatus.kOk' and r['model_status']=='HighsModelStatus.kOptimal'
 assert r['message']=='Optimal' and r['length']==57 and r['finite'] and r['value_valid']
 opt=r['options']
 assert opt['solver']=='simplex' and opt['simplex_strategy']==1 and opt['presolve']=='off' and opt['ipm_iteration_limit']==0 and opt['run_crossover']=='off' and opt['threads']==2
 assert opt['primal_feasibility_tolerance']==opt['dual_feasibility_tolerance']==1e-8
 assert r['counters']['ipm_iteration_count']==r['counters']['crossover_iteration_count']==0
 log=g('solver.log').read_text()
 assert not badpat.search(log)
 si=r['counters']['simplex_iteration_count'];sumsi+=si
 assert si==0 or re.search(r'Using EKK dual simplex solver',log,re.I)
 data=g('native.bin').read_bytes();assert len(data)==57*8 and r['native_sha']==sha(g('native.bin'))
 x=struct.unpack('<57d',data);assert all(map(math.isfinite,x))
 q=list(map(int,g('q.txt').read_text().split()))
 assert q==[2**40]+list(map(quant,x[:-1])) and len(q)==57 and min(q)>=2**10 and max(q)<=2**60
 assert r['gamma']==s['gamma']==x[-1] and r['min_c']==min(x[:-1]) and r['max_c']==max(x[:-1])
 allq.append(tuple(q))
 master=[list(map(int,l.split())) for l in g('master.tsv').read_text().splitlines()]
 assert all(len(a)==57 for a in master)
 assert r['shape']==[len(master),57] and s['master_rows']==len(master)
 assert r['nnz']==len(master)+sum(sum(v!=0 for v in a[1:]) for a in master)
 for key,file in [('master_sha','master.tsv'),('q_sha','q.txt'),('cuts_sha','cuts.tsv'),('all_rows_sha','rows.tsv')]:assert s[key]==sha(g(file))
 assert s['iteration']==k
 print('ITER',k,'guard PASS','simplex',si,'gamma',r['gamma'],'q bounds',min(q),max(q),'master',len(master),'native dual_valid flag',r['dual_valid'])
assert all(q==allq[9] for q in allq[9:])
print('all iterations 10–18 identical exact q; total simplex iterations',sumsi)
monitor=json.loads((p/'monitor-receipt.json').read_text())
assert monitor['stop_reason'] is None and monitor['exit']==0
print('monitor',monitor)
# Observe artifact inventory only; no dual vector extraction or optimizer.
names=[x.name for x in p.rglob('*') if x.is_file()]
print('dual-named artifact paths',[x for x in names if 'dual' in x.lower()])
assert not (p/'q.txt').exists() and not (p/'exact.log').exists()
print('no terminal proof q or exact success receipt; only native 57-column primal vectors persisted')
for s,line in zip(res['summary'],[l for l in Path('peer.log').read_text().splitlines() if l.startswith('ITER ')]):
 t=line.split();v={t[i]:t[i+1] for i in range(0,len(t)-1,2)}
 assert int(v['ITER'])==s['iteration'] and int(v['master'])==s['master_rows']
 for k1,k2 in [('negatives','negative'),('zero','zero'),('argmin','argmin'),('added','added')]:assert int(v[k1])==s[k2]
 assert v['min']==s['min_margin'] and v['max']==s['max_margin']
 assert int(v['terms'])==8840930
assert sha(p/'iter18-q.txt')=='1733d8d76898356bd5873ddbc0d78aa454954b6c489a483f494c140160dcd3d0'
print('all 18 independent exact row extrema/counts and selected batches match full author summary; terminal hash verified')
