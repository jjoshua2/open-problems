"""Warm start from effective electron-only attractive Hubbard chain; group each e-ph cell."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np, logging, time, argparse, json
from pathlib import Path
from math import exp
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Lattice
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from tenpy.linalg import np_conserved as npc
from tenpy.tools import hdf5_io
from lf_dmrg_folded import HubbardHolsteinAP,term_energy,folded_order

class ElectronicAP(CouplingMPOModel):
    def __init__(self,es,L,Ueff,teff):
        self._es=es; super().__init__(dict(L=L,Ueff=Ueff,teff=teff))
    def init_lattice(self,p):
        L=p.get('L',32,int);lat=Lattice([L],[self._es],bc='open',bc_MPS='finite',order='default');lat.order=folded_order(L,1);return lat
    def init_terms(self,p):
        L=p.get('L',32,int);u=p.get('Ueff',-1.,'real');t=p.get('teff',1.,'real')
        self.add_onsite(u,0,'NuNd')
        for i in range(L):
            j=(i+1)%L; a=t if i==L-1 else -t
            self.add_local_term(a,[('Cdu',[i,0]),('Cu',[j,0])],plus_hc=True)
            self.add_local_term(a,[('Cdd',[i,0]),('Cd',[j,0])],plus_hc=True)

def group_vacuum(epsi,sites,groups):
    """Exact product embedding of electron B-tensors with local oscillator vacuum, then group."""
    epsi.canonical_form()
    Bs=[];Ss=[]
    for i,group in enumerate(groups):
        e=epsi.get_B(i,form='B').copy().replace_label('p','p0')
        bsite=sites[2*i+1]
        vac=np.zeros(bsite.dim);vac[bsite.state_labels['0']]=1
        v=npc.Array.from_ndarray(vac,[bsite.leg],labels=['p1'])
        B=npc.outer(e,v).itranspose(['vL','p0','p1','vR']).combine_legs([['p0','p1']],new_axes=[1],qconj=[+1])
        B.legs[1].test_equal(group.leg);B.iset_leg_labels(['vL','p','vR'])
        Bs.append(B);Ss.append(epsi.get_SL(i))
    Ss.append(epsi.get_SR(epsi.L-1))
    # Grouped site contains two physical MPS sites but one physical lattice cell.
    psi=MPS(groups,Bs,Ss,bc='finite',form='B',norm=1.)
    psi.grouped=2
    psi.canonical_form()
    return psi

def run_dmrg(psi,M,chi,sweeps):
    engine=dmrg.TwoSiteDMRGEngine(psi,M,dict(mixer=True,max_E_err=1e-9,max_sweeps=sweeps,min_sweeps=3,max_trunc_err=.01,max_N_sites_per_ring=64,trunc_params={'chi_max':chi,'svd_min':1e-11}))
    E,_=engine.run()
    trunc=float(np.max(engine.trunc_err_list)) if len(engine.trunc_err_list) else None
    psi.canonical_form()
    return float(E),trunc

def measure_grouped(psi,M,ungrouped,L,U,w,g,alpha,label,seconds,est=None,trunc=None):
    empo=float(M.H_MPO.expectation_value(psi))
    spl=psi.copy()
    before=spl.norm
    err=spl.group_split(dict(chi_max=4*max(psi.chi),svd_min=1e-14))
    # No physically meaningful compression from merely restoring e/ph ordering.
    assert err.eps<1e-12,err
    spl.canonical_form()
    eterm=term_energy(ungrouped,spl,L,U,w,g,alpha)
    e2=float(ungrouped.H_MPO.expectation_value(spl))
    assert abs(empo-eterm)<1e-7 and abs(empo-e2)<1e-7,(empo,eterm,e2)
    nup=float(np.real(sum(spl.expectation_value_term([('Nu',2*i)],autoJW=True) for i in range(L))))
    ndn=float(np.real(sum(spl.expectation_value_term([('Nd',2*i)],autoJW=True) for i in range(L))))
    assert abs(nup-L//2)<1e-7 and abs(ndn-L//2)<1e-7,(nup,ndn)
    offset=M.offset(L//2)
    return dict(label=label,actual_chi=max(psi.chi),E_total=empo+offset,E_site=(empo+offset)/L,MPO=empo,term_sum=eterm,ungrouped_MPO=e2,Nup=nup,Ndn=ndn,split_truncerr=err.eps,offset=offset,seconds=seconds,stated_DMRG_E=est,max_trunc_err=trunc)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--L',type=int,default=32);ap.add_argument('--nmax',type=int,default=1)
    ap.add_argument('--echi',nargs='+',type=int,default=[64,128,256]);ap.add_argument('--esweeps',type=int,default=7)
    ap.add_argument('--chi',nargs='+',type=int,default=[128,256]);ap.add_argument('--sweeps',type=int,default=6)
    ap.add_argument('--U',type=float,default=1.);ap.add_argument('--w',type=float,default=5.);ap.add_argument('--g',type=float,default=2.2360679775)
    ap.add_argument('--fraction',type=float,default=1.);ap.add_argument('--out',default='warm_results.json');ap.add_argument('--checkpoint-prefix',default=None);ap.add_argument('--load-electron',default=None);a=ap.parse_args()
    logging.basicConfig(level=logging.INFO)
    alpha=a.fraction*a.g/a.w
    M=HubbardHolsteinAP(dict(L=a.L,nmax=a.nmax,U=a.U,w=a.w,g=a.g,alpha=alpha))
    M_orig=HubbardHolsteinAP(dict(L=a.L,nmax=a.nmax,U=a.U,w=a.w,g=a.g,alpha=alpha))
    sites=M.lat.mps_sites();Ueff=a.U+2*(a.w*alpha*alpha-2*a.g*alpha);teff=exp(-alpha*alpha)
    em=ElectronicAP(sites[0],a.L,Ueff,teff)
    product=['up' if i%2==0 else 'down' for i in range(a.L)]
    if a.load_electron:
        saved=hdf5_io.load(a.load_electron)
        meta=saved['metadata']
        assert all(meta[k]==getattr(a,k) for k in ('L','U','w','g','fraction'))
        epsi=saved['psi'];assert epsi.L==a.L
        for old,new in zip(epsi.sites,em.lat.mps_sites()):old.leg.test_equal(new.leg)
        E0=float(em.H_MPO.expectation_value(epsi))
    else:
        epsi=MPS.from_product_state(em.lat.mps_sites(),product,bc='finite')
    records=[]
    for chi in ([] if a.load_electron else a.echi):
        t=time.time();Ed,tr=run_dmrg(epsi,em,chi,a.esweeps)
        E0=float(em.H_MPO.expectation_value(epsi))
        rec=dict(label='effective_electronic',chi=chi,actual_chi=max(epsi.chi),effective_E=E0,physical_vacuum_E=E0+M.offset(a.L//2),physical_vacuum_site=(E0+M.offset(a.L//2))/a.L,Ueff=Ueff,teff=teff,max_trunc_err=tr,seconds=time.time()-t)
        print(json.dumps(rec),flush=True);records.append(rec);Path(a.out).write_text(json.dumps(records,indent=2))
    if a.checkpoint_prefix and not a.load_electron: hdf5_io.save(dict(psi=epsi,metadata=vars(a)),a.checkpoint_prefix+'_electron.h5')
    groups=M.group_sites(2)
    psi=group_vacuum(epsi,sites,groups)
    rec=measure_grouped(psi,M,M_orig,a.L,a.U,a.w,a.g,alpha,'embedded_vacuum',0.)
    assert abs(rec['MPO']-E0)<1e-8,(rec['MPO'],E0)
    print(json.dumps(rec),flush=True);records.append(rec);Path(a.out).write_text(json.dumps(records,indent=2))
    del epsi
    err=psi.group_split(dict(chi_max=4*max(psi.chi),svd_min=1e-14));assert err.eps<1e-12
    psi.canonical_form()
    # Preserve exact embedded electron⊗vacuum but optimize on cheaper separate e/ph sites.
    assert abs(M_orig.H_MPO.expectation_value(psi)-E0)<1e-8
    for chi in a.chi:
        t=time.time();Ed,tr=run_dmrg(psi,M_orig,chi,a.sweeps)
        empo=float(M_orig.H_MPO.expectation_value(psi))
        eterm=term_energy(M_orig,psi,a.L,a.U,a.w,a.g,alpha)
        assert abs(empo-eterm)<1e-7,(empo,eterm)
        nup=float(np.real(sum(psi.expectation_value_term([('Nu',2*i)],autoJW=True) for i in range(a.L))))
        ndn=float(np.real(sum(psi.expectation_value_term([('Nd',2*i)],autoJW=True) for i in range(a.L))))
        assert abs(nup-a.L//2)<1e-7 and abs(ndn-a.L//2)<1e-7,(nup,ndn)
        offset=M_orig.offset(a.L//2)
        rec=dict(label='warm_interleaved_full',actual_chi=max(psi.chi),E_total=empo+offset,E_site=(empo+offset)/a.L,MPO=empo,term_sum=eterm,Nup=nup,Ndn=ndn,offset=offset,seconds=time.time()-t,stated_DMRG_E=Ed,max_trunc_err=tr)
        rec.update(chi=chi,nmax=a.nmax,fraction=a.fraction,alpha=alpha,L=a.L)
        if a.checkpoint_prefix: hdf5_io.save(dict(psi=psi,metadata=vars(a),record=rec),a.checkpoint_prefix+f'_chi{chi}.h5')
        print(json.dumps(rec),flush=True);records.append(rec);Path(a.out).write_text(json.dumps(records,indent=2))
if __name__=='__main__':main()
