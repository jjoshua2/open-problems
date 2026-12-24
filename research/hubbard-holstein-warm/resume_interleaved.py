"""Continue the ordinary interleaved cap2 state at larger chi, no reseeding."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import json,time,argparse
from pathlib import Path
import numpy as np
from tenpy.tools import hdf5_io
from warm_lf_interleaved import HubbardHolsteinAP,term_energy,run_dmrg

def main():
 p=argparse.ArgumentParser();p.add_argument('--load',required=True);p.add_argument('--chi',type=int,default=384);p.add_argument('--sweeps',type=int,default=4);p.add_argument('--prefix',required=True);a=p.parse_args()
 import logging;logging.basicConfig(level=logging.INFO)
 saved=hdf5_io.load(a.load);meta=saved['metadata'];psi=saved['psi'];assert psi.L==2*meta['L']
 L,U,w,g,nmax,fraction=(meta[k] for k in ('L','U','w','g','nmax','fraction'));alpha=fraction*g/w
 assert (L,U,w,g,nmax,fraction)==(32,1.,5.,2.2360679775,2,.5)
 M=HubbardHolsteinAP(dict(L=L,U=U,w=w,g=g,nmax=nmax,alpha=alpha))
 for old,new in zip(psi.sites,M.lat.mps_sites()):old.leg.test_equal(new.leg)
 def measure(label,elapsed,tr=None,ed=None):
  psi.canonical_form();e=float(M.H_MPO.expectation_value(psi));et=term_energy(M,psi,L,U,w,g,alpha);assert abs(e-et)<1e-7,(e,et)
  nu,nd=[float(np.real(sum(psi.expectation_value_term([(o,2*i)],autoJW=True) for i in range(L)))) for o in ('Nu','Nd')];assert abs(nu-16)<1e-7 and abs(nd-16)<1e-7
  offset=M.offset(L//2);r=dict(label=label,E_total=e+offset,E_site=(e+offset)/L,MPO=e,term_sum=et,Nup=nu,Ndn=nd,offset=offset,actual_chi=max(psi.chi),max_trunc_err=tr,stated_DMRG_E=ed,seconds=elapsed)
  print(json.dumps(r),flush=True);return r
 r0=measure('before',0);assert abs(r0['E_total']-saved['record']['E_total'])<1e-7
 t=time.time();ed,tr=run_dmrg(psi,M,a.chi,a.sweeps);r=measure('after',time.time()-t,tr,ed)
 hdf5_io.save(dict(psi=psi,metadata=meta,record=r),a.prefix+'.h5');Path(a.prefix+'.json').write_text(json.dumps([r0,r],indent=2))
if __name__=='__main__':main()
