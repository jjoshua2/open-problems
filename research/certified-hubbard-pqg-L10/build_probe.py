import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import time,sys,resource
from exact_finite import orig,operator_extra
import numpy as np
L=10;U=2;N=L*L;v=sys.argv[1]
t=time.time()
def log(*a):print(time.time()-t,*a,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
lat=orig.Lattice(L);lat.orbits()
log('orbit dimensions',lat.m,lat.nn)
nb,half,three,prs,tri=orig.local_operators(lat,operator_extra(L,v));log('local operator count',len(half),len(three))
if len(sys.argv)>2:
 R=orig.Relaxation(L,float(U),N,operator_extra(L,v));log('model dimensions',R.mx,R.nz,len(R.f),R.nx,R.no,'Ex MB',R.Ex.nbytes/1e6)
 if len(sys.argv)>3:
  S=orig.Solver(R);log('solver built')
