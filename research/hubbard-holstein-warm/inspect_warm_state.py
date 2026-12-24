"""Postprocess saved grouped MPS without retraining: occupation of top phonon level, energy decomposition."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np,sys,json
from tenpy.tools import hdf5_io
from lf_dmrg import HubbardHolsteinAP
obj=hdf5_io.load(sys.argv[1]);psi=obj['psi'];meta=obj['metadata']
L=meta['L'];m=meta['nmax'];U=meta['U'];w=meta['w'];g=meta['g'];alpha=meta['fraction']*g/w
if psi.grouped>1:
    err=psi.group_split({'chi_max':4*max(psi.chi),'svd_min':1e-14});assert err.eps<1e-12
psi.canonical_form()
model=HubbardHolsteinAP(dict(L=L,nmax=m,U=U,w=w,g=g,alpha=alpha))
top=psi.sites[1]
P=np.zeros((top.dim,top.dim));idx=top.state_labels[str(m)];P[idx,idx]=1
if not top.valid_opname('Ptop'):
    top.add_op('Ptop',P,hc='Ptop')
# Every boson site may share one Site object after serialization; handle both cases.
for b in psi.sites[1::2]:
    if not b.valid_opname('Ptop'):b.add_op('Ptop',P,hc='Ptop')
avg=lambda v:float(np.real(np.mean(v)))
p_top=avg([psi.expectation_value_term([('Ptop',2*i+1)]) for i in range(L)])
phon=avg([psi.expectation_value_term([('N',2*i+1)]) for i in range(L)])
doublon=avg([psi.expectation_value_term([('NuNd',2*i)],autoJW=True) for i in range(L)])
mix=avg([psi.expectation_value_term([('Ndev',2*i),('X',2*i+1)],autoJW=True) for i in range(L)])
kin=[]
for i in range(L):
 j=(i+1)%L;coef=1 if i==L-1 else -1
 kin.append(sum(2*coef*np.real(psi.expectation_value_term([(cd,2*i),('Dp',2*i+1),(c,2*j),('Dm',2*j+1)],autoJW=True)) for cd,c in [('Cdu','Cu'),('Cdd','Cd')]))
Ueff=U+2*(w*alpha*alpha-2*g*alpha)
total=avg(kin)+Ueff*doublon+w*phon+(g-w*alpha)*mix+model.offset(L//2)/L
MPO=float(model.H_MPO.expectation_value(psi))/L+model.offset(L//2)/L
assert abs(total-MPO)<1e-8
print(json.dumps(dict(L=L,nmax=m,alpha=alpha,P_top_displaced=p_top,mean_displaced_phonon=phon,double_occupancy=doublon,density_phonon_mix=mix,kinetic_per_site=avg(kin),interaction_per_site=Ueff*doublon,phonon_per_site=w*phon,residual_coupling_per_site=(g-w*alpha)*mix,offset_per_site=model.offset(L//2)/L,E_site=total,MPO_site=MPO),indent=2))
