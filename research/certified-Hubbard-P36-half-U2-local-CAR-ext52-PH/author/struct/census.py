"""Structural-only local CAR census. No state, candidate, objective evaluation or solve."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
import json,time,resource,numpy as np
import exact_finite as exact
import phsym
from pathlib import Path
orig=exact.orig
base=exact.operator_extra
def ext52(L,variant='ext52_ph'):
 assert L==6 and variant=='ext52_ph'
 ext=base(L,'ext36')
 nb=[(1,0),(-1,0),(0,1),(0,-1)]
 pairs=[(a,(2*b[0],2*b[1])) for a in nb for b in nb if a[0]*b[0]+a[1]*b[1]==0]
 assert len(pairs)==8
 out=ext+pairs+[(b,a) for a,b in pairs]
 assert len(out)==len(set(out)) and len(out)==len(ext)+16
 return out
exact.operator_extra=ext52
t=time.monotonic()
R=exact.exact_relaxation(6,2,36,'ext52_ph') if False else orig.Relaxation(6,2.,36,ext52(6))
phsym.extend(R)
old12=orig.local_operators(R.lat,base(6,'ext12'))
old36=orig.local_operators(R.lat,base(6,'ext36'))
assert len(R.prs)==len(set(R.prs)) and len(R.tri)==len(set(R.tri))
assert R.prs[:len(old12[3])]==old12[3] and R.tri[:len(old12[4])]==old12[4]
assert R.prs[:len(old36[3])]==old36[3] and R.tri[:len(old36[4])]==old36[4]
# Verify D4 closure of actual coordinate pairs before momentum folding.
es=set(ext52(6))
for a,b in es:
 for swap in (False,True):
  for sx in (-1,1):
   for sy in (-1,1):
    tr=lambda z:(sx*z[swap],sy*z[1-swap])
    assert (tr(a),tr(b)) in es
out=dict(L=6,U=2,N=36,added=16,old12=[len(old12[1]),len(old12[3]),len(old12[4])],old36=[len(old36[1]),len(old36[3]),len(old36[4])],no=R.no,global_mx=R.mx,local_nz=R.nz,equalities=len(R.f),dense_equality_rows=R.nx,ph_rows=len(R.ph),codes={k:len(v[0]) for k,v in R.codes.items()},classes=R.ncls,B_entries=[len(v[2]) for v in R.B],B_array_bytes=[sum(x.nbytes for x in b if isinstance(x,np.ndarray)) for b in R.B],local_rows=[len(v[-1]) for v in R.B],rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,seconds=time.monotonic()-t)
print(json.dumps(out,indent=2));Path('census.json').write_text(json.dumps(out,indent=2)+'\n')
