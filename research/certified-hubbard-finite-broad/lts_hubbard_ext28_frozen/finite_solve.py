"""Finite separately solved PQG/local-moment bounds. Attributed numerical solver; exact check separately."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[v]='1'
import sys,time,resource,json,argparse
from pathlib import Path
from exact_finite import orig,operator_extra
import numpy as np

def main():
 ap=argparse.ArgumentParser();ap.add_argument('L',type=int);ap.add_argument('U',type=int);ap.add_argument('nf',type=int);ap.add_argument('variant');ap.add_argument('iterations',type=int);ap.add_argument('prefix');a=ap.parse_args();t=time.time()
 extra=operator_extra(a.L,a.variant);R=orig.Relaxation(a.L,float(a.U),2*a.nf,extra)
 if a.variant.endswith('_ph'):
  import phsym;R=phsym.extend(R);print('PH equalities',len(R.ph),flush=True)
 print('built',R.mx,R.nz,len(R.f),R.no,'seconds',time.time()-t,'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
 assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss < 1400*1024
 S=orig.Solver(R);print('solver built',time.time()-t,'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
 assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss < 1500*1024
 best=-1e20
 for i,(X,F,mu) in enumerate(S.certificate(*S.run(a.iterations,.03,orig.log))):
  val=orig.certified_lower(R,X,F,mu,orig.log);print('proposal',i,val,flush=True)
  if val>best:
   best=val;np.savez_compressed(a.prefix+'.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=val)
 out=dict(L=a.L,U=a.U,nf=a.nf,variant=a.variant,it=a.iterations,proposal=best,no=R.no,nz=R.nz,neq=len(R.f),seconds=time.time()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
 Path(a.prefix+'_proposal.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
if __name__=='__main__':main()
