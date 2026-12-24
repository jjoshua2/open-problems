"""Standalone upper candidate with only forward χ1280 sweep; no checkpoint assets."""
from pathlib import Path
p=Path(__file__).resolve().parent
u=(p.parent/'lts_hubbard_external_upper349888/run.py').read_text()
aux=u[u.index('def check('):u.index('# =============================================================================\n# PART 1')]
src=u[u.index('QN_LOC ='):u.index('def certify_ub_dmrg_krylov():')]
a=(p.parent/'lts_hubbard_external_upper349888/audit_mpo.py').read_text()
audit=a[a.index('def matrices():'):a.index("if __name__=='__main__':")]
base=(p/'baseline_source.py').read_text()
e=(p/'explore.py').read_text()
validate=e[e.index('def validate('):e.index('def polish(')]
polish=e[e.index('def polish('):e.index('def main(')]
polish=polish.replace("  if time.time()-START>deadline:\n   print('bounded partial forward stop',k,flush=True);return mps\n",'').replace(" save_mps(P/'polished_forward_f32.npz',mps)\n if time.time()-START>deadline-60:return mps\n",'').replace("  if time.time()-START>deadline:print('bounded partial reverse stop',k,flush=True);return mps\n",'')
h=(p/'enhance.py').read_text()
forward=h[h.index('def optimize('):h.index(" e.save_mps(p/'torus1280_forward_f32.npz',mps)")]
forward=forward.replace("def optimize(mps,mpo,chi=1280,limit=320):","def forward1280(mps,mpo,chi=1280):").replace("e.build_","build_").replace("e.optimize_","optimize_").replace("elapsed()","(time.time()-START)").replace("e.rss()","rss()").replace("  if (time.time()-START)>limit or rss()>2400*1024:print('bounded forward stop',k,flush=True);return mps\n",'')
forward+=' return mps\n'
header='''# Certified upper-only study 8x8 periodic Hubbard U8, 28+28.
# Baseline MPS and Higham certifier from raidwaleed LTS PR #349888,
# pinned head 7d706f6fcc8ae0ded448a09ba25883ae7f0e252c, source blob
# 271d4d407663c044ae9d1c32eace7f33af99f9b3, Apache-2.0.
# Original contribution: full torus one-site sweep then forward two-site chi1280
# and new two-vector variational Rayleigh quotient, 16x error-radius slack.
# No checkpoint file is read. Elementary lower below certifies starter only;
# previously submitted stronger lower remains separate.
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import sys,time,math,json,resource,gc
from fractions import Fraction as F
from fractions import Fraction
from collections import Counter,defaultdict
from itertools import product
import numpy as np
START=time.time()
orig=sys.modules[__name__]
def rss():return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
'''
main='''
def free_lower():
    # U D >=0. Exact integer radical enclosure of all free one-particle levels.
    Z=1<<60;r=math.isqrt(Z*Z//2);assert 2*r*r<=Z*Z<2*(r+1)**2
    c=[Z,r+1,0,-r,-Z,-r,0,r+1]  # outward upper to cos(2π k/8)
    vals=sorted(-2*(x+y) for x in c for y in c)
    return F(2*sum(vals[:28]),64*Z)

def main():
    matrices();check_torus();check_small()
    mps,phi,mpo,bonds=train_baseline()
    mps=polish(mps,mpo)
    mps=forward1280(mps,mpo)
    b4=canonical(mps);del mps;gc.collect()
    b1=canonical(phi);del phi;gc.collect()
    couples={(1,1):pair(b1,b1,mpo),(4,4):pair(b4,b4,mpo),(1,4):pair(b1,b4,mpo)}
    best=min((enclosure(couples,[4]),enclosure(couples,[1,4])),key=lambda x:F(x['raw_upper']))
    lo=free_lower();hi=F(best['raw_upper'])
    print('# time',time.time()-START,'RSS KiB',rss(),'raw upper',str(hi),flush=True)
    print(json.dumps({'interval':[frac_floor_dec(lo,5),frac_ceil_dec(hi,8)]}))
if __name__=='__main__':main()
'''
s=header+aux+src+'\n'+audit+'\n'+base+'\n'+validate+'\n'+polish+'\n'+forward+'\n'+main
compile(s,'standalone_forward/run.py','exec')
d=p/'standalone_forward';(d/'run.py').write_text(s)
print('size',len(s.encode()),'bytes')
