"""One fixed ext36_ph trial, same P36 U6. No score-based candidate selection."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[v]='1'
import time,sys,json,resource,hashlib
import numpy as np
from pathlib import Path
from exact_finite import orig,operator_extra
import phsym
from solve_small import advance,pad,log
P=Path(__file__).resolve().parent
prior=P.parent/'prior-U6.npz'
assert hashlib.sha256(prior.read_bytes()).hexdigest()=='a1c2bdd2dd57b22b0fcb3eec37898a43412972b07d5e4b4062b729e314aefa25'
src=(P.parent/'source-P36-U6.json').read_bytes()
assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='6dd60d29a0ac350aea9768b8158616b486b34b63'
meta=json.loads(src);assert meta['instance_id']=='Hubbard/square_36_P_18_6' and meta['n_sites']==36 and meta['boundary']=='P' and meta['params']==dict(Nf=18,U=6)
R=orig.Relaxation(6,6.,36,operator_extra(6,'ext36_ph'));phsym.extend(R)
assert R.mx==1850 and R.nz==28241 and len(R.f)==827 and len(R.ph)==197 and R.no==[98, 98, 38, 38]
old12=orig.local_operators(R.lat,operator_extra(6,'ext12'))
old36=orig.local_operators(R.lat,operator_extra(6,'ext36'))
assert len(R.prs)==len(set(R.prs)) and len(R.tri)==len(set(R.tri))
assert R.prs[:len(old12[3])]==old12[3] and R.tri[:len(old12[4])]==old12[4]
assert R.prs[:len(old36[3])]==old36[3] and R.tri[:len(old36[4])]==old36[4]
oldextra=operator_extra(6,'ext36');newextra=operator_extra(6,'ext52')
assert newextra[:len(oldextra)]==oldextra and len(newextra)==len(oldextra)+16
assert all((a[0]*b[0]+a[1]*b[1])==0 and sorted([a[0]**2+a[1]**2,b[0]**2+b[1]**2])==[1,4] for a,b in newextra[len(oldextra):])
assert len({(tuple(x%6 for x in a),tuple(x%6 for x in b)) for a,b in newextra[len(oldextra):]})==16
assert len(R.prs)==len(old36[3]) and len(R.tri)==len(old36[4])

log('dimensions',R.mx,R.nz,len(R.f),R.no,'PH rows',len(R.ph))
S=orig.Solver(R);log('solver built')
with np.load(prior,allow_pickle=False) as a:
 assert a['X'].shape==(40,36,36) and [a[f'F{i}'].shape for i in range(4)]==[(10,98,98),(10,98,98),(10,38,38),(10,38,38)]
 X=S.positive_big(a['X'])
 F0=[S.positive(x) for x in S.reduce(pad([a[f'F{i}'] for i in range(4)],R.no))]
rho=.008
state=(0,rho,0*S.C,-X/rho,[0*q for q in S.LC],[-x/(rho*S.gam) for x in F0])
del X,F0
log('initial numerical state prior ext36 dual, identity; zero primal',rho)
# Original advance routine, unchanged schedule. No intermediate certify/score-based selection.
state=advance(S,2000,state,6)
it,rho,Z,Y,FZ,FY=state
assert it==2000
log('fixed updates complete',it,rho)
np.savez_compressed(P/'final-state.npz',it=it,rho=rho,Z=Z,Y=Y,**{f'FZ{i}':x for i,x in enumerate(FZ)},**{f'FY{i}':x for i,x in enumerate(FY)})
candidates=S.certificate(-rho*Y,[-rho*S.gam*y for y in FY],stops=(48,))
X,F,mu=next(candidates)
# Freeze exactly one proposal, no numerical candidate score evaluated.
assert X.shape==(4*R.lat.nn,R.lat.V,R.lat.V) and len(F)==4 and mu.size==len(R.f)
assert np.all(np.isfinite(X)) and np.all(np.isfinite(mu)) and all(np.all(np.isfinite(f)) for f in F)
np.savez_compressed(P/'candidate.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)})
assert next(candidates,None) is None
receipt=dict(iterations=it,certificate_stop=48,rho=rho,source_seed_sha=hashlib.sha256(prior.read_bytes()).hexdigest(),candidate_sha=hashlib.sha256((P/'candidate.npz').read_bytes()).hexdigest(),no=R.no,global_mx=R.mx,local_nz=R.nz,neq=len(R.f),rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
(P/'solve-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
log('sole candidate frozen',receipt)
