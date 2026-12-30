from pathlib import Path
from fractions import Fraction as F
from math import isfinite
import struct,json,re
base=Path('/tmp/p36_cone_direct')
f=base/'lp-frozen.bin';a=f.read_bytes()
assert len(a)==7343*8
x=struct.unpack('<7343d',a)
assert all(map(isfinite,x))
q=list(map(int,(base/'q.txt').read_text().split()))
assert len(q)==57
def nearest(v):
 a=F.from_float(v)*2**40
 mag=abs(a);n,r=divmod(mag.numerator,mag.denominator)
 if 2*r>=mag.denominator:n+=1
 return -n if a<0 else n
assert list(map(nearest,x[:57]))==q
assert min(q)>=2**10 and max(q)<=2**60
assert q[0]!=2**40 and x[0]!=1
print('frozen full vector finite',len(x),'all 57 ties-away exact', 'gamma',x[-1], 'q min/max',min(q),max(q))
print('normalization FAIL', 'returned c_-28 exact',F.from_float(x[0]), 'q0',q[0], 'required',2**40, 'delta',q[0]-2**40)
receipt=json.loads((base/'lp-receipt.json').read_text())
assert receipt['counters']=={'ipm_iteration_count':98,'simplex_iteration_count':0,'crossover_iteration_count':0}
assert receipt['guard'] and receipt['fallback']==[] and receipt['model_status']=='HighsModelStatus.kUnknown' and receipt['run_status']=='HighsStatus.kWarning'
assert receipt['col_length']==7343 and receipt['finite'] and receipt['gamma']==x[-1]
assert receipt['min_c']==min(x[:57]) and receipt['max_c']==max(x[:57])
assert receipt['q_min']==min(q) and receipt['q_max']==max(q)
assert "'ipm'" in receipt['options']['solver'] and "'off'" in receipt['options']['run_crossover'] and receipt['options']['simplex_iteration_limit'].endswith('0)')
log=(base/'lp.log').read_text()
assert not re.search(r'clean up with simplex|Using EKK|FORBIDDEN_FALLBACK_INTERRUPT|Starting crossover|Running crossover as requested',log,re.I)
print('solver guard matches 98 IPM, zero simplex/crossover, Unknown warning, no fallback')
monitor=json.loads((base/'monitor-receipt.json').read_text())
assert monitor['stop_reason'] is None and monitor['exit']==0
print('monitor elapsed',monitor['elapsed'],'peak group KiB',monitor['peak_group_rss_kib'],'min host available KiB',monitor['min_host_available_kib'])
