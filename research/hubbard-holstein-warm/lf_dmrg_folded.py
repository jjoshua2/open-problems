"""Electron and truncated phonon sites interleaved in a finite MPS with physical AP seam."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np, logging, time, argparse, json
from math import factorial,sqrt,exp
from pathlib import Path
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Lattice
from tenpy.networks.site import SpinHalfFermionSite, BosonSite,set_common_charges
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

def folded_order(L,nsites):
    order=[0]
    k=1;j=L-1
    while k<=j:
      order.append(k);k+=1
      if k<=j:order.append(j);j-=1
    assert sorted(order)==list(range(L))
    return np.array([[i,u] for i in order for u in range(nsites)])

def disp_mat(nmax,alpha):
    # Exact analytical number-basis matrix elements of full infinite oscillator D(alpha), then projected.
    q=np.empty((nmax+1,nmax+1))
    for m in range(nmax+1):
     for n in range(nmax+1):
      q[m,n]=exp(-alpha*alpha/2)*sqrt(factorial(m)*factorial(n))*sum((-1)**(n-k)*alpha**(m+n-2*k)/(factorial(m-k)*factorial(n-k)*factorial(k)) for k in range(min(m,n)+1))
    return q

class HubbardHolsteinAP(CouplingMPOModel):
    def init_lattice(self, params):
        L=params.get("L",32,int);nmax=params.get("nmax",2,int)
        e=SpinHalfFermionSite(cons_N='N',cons_Sz='Sz')
        b=BosonSite(Nmax=nmax,conserve=None)
        set_common_charges([e,b],new_charges='independent')
        b.add_op('X',b.get_op('B')+b.get_op('Bd'),hc='X')
        alpha=params.get('alpha',0.,'real')
        Q=disp_mat(nmax,alpha)
        b.add_op('Dp',Q,hc='Dm')
        b.add_op('Dm',Q.T,hc='Dp')
        e.add_op('Ndev',e.get_op('Ntot')-e.get_op('Id'),hc='Ndev')
        # Finite MPS open; physical periodic couplings are manually added with one negative t wrap.
        lat=Lattice([L],[e,b],bc='open',bc_MPS='finite',order='default');lat.order=folded_order(L,2);return lat
    def init_terms(self, params):
        L=params.get('L',32,int);U=params.get('U',1.,'real');w=params.get('w',5.,'real');g=params.get('g',2.2360679775,'real')
        alpha=params.get('alpha',0.,'real')
        self.add_onsite(U+2*(w*alpha*alpha-2*g*alpha),0,'NuNd')
        self.add_onsite(w,1,'N')
        # Uniform displacement b=a-g/w, residual density coupling.
        for i in range(L):
            self.add_local_term(g-w*alpha,[('Ndev',[i,0]),('X',[i,1])])
            j=(i+1)%L
            coeff=1 if i==L-1 else -1
            self.add_local_term(coeff,[('Cdu',[i,0]),('Dp',[i,1]),('Cu',[j,0]),('Dm',[j,1])],plus_hc=True)
            self.add_local_term(coeff,[('Cdd',[i,0]),('Dp',[i,1]),('Cd',[j,0]),('Dm',[j,1])],plus_hc=True)
    def offset(self, nf):
        L=self.options.get('L',32,int);g=self.options.get('g',2.2360679775,'real');w=self.options.get('w',5.,'real')
        return (L-4*nf)*g*g/w

def term_energy(model,psi,L,U,w,g,alpha):
    # Independent sum of elementary local-term expectations with explicit fermion ordering helper.
    e=0.0
    for i in range(L):
        ei=model.lat.lat2mps_idx([i,0]);bi=model.lat.lat2mps_idx([i,1]);ej=model.lat.lat2mps_idx([(i+1)%L,0]);bj=model.lat.lat2mps_idx([(i+1)%L,1]);e+=(U+2*(w*alpha*alpha-2*g*alpha))*psi.expectation_value_term([('NuNd',ei)],autoJW=True)
        e+=w*psi.expectation_value_term([('N',bi)],autoJW=True)
        e+=(g-w*alpha)*psi.expectation_value_term([('Ndev',ei),('X',bi)],autoJW=True)
        j=(i+1)%L
        coeff=1 if i==L-1 else -1
        for cd,c in [('Cdu','Cu'),('Cdd','Cd')]:
            a=psi.expectation_value_term([(cd,ei),('Dp',bi),(c,ej),('Dm',bj)],autoJW=True)
            e+=2*coeff*np.real(a)
    return float(np.real(e))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--L',type=int,default=32);ap.add_argument('--nmax',type=int,default=2)
    ap.add_argument('--chi',nargs='+',type=int,default=[64,128,256]);ap.add_argument('--sweeps',type=int,default=8)
    ap.add_argument('--U',type=float,default=1.);ap.add_argument('--w',type=float,default=5.);ap.add_argument('--g',type=float,default=2.2360679775)
    ap.add_argument('--out',default='hh32_results.json');ap.add_argument('--fraction',type=float,default=1.0)
    a=ap.parse_args()
    logging.basicConfig(level=logging.INFO)
    alpha=a.fraction*a.g/a.w
    M=HubbardHolsteinAP(dict(L=a.L,nmax=a.nmax,U=a.U,w=a.w,g=a.g,alpha=alpha))
    product=[]
    for i in range(a.L):product += ['up' if i%2==0 else 'down','0']
    print('MPS site labels',[s.state_labels for s in M.lat.mps_sites()[:2]],flush=True)
    psi=MPS.from_product_state(M.lat.mps_sites(),product,bc='finite')
    records=[]
    for chi in a.chi:
        t=time.time()
        res=dmrg.run(psi,M,dict(mixer=True,max_E_err=1e-8,max_sweeps=a.sweeps,min_sweeps=3,max_trunc_err=0.01,trunc_params={'chi_max':chi,'svd_min':1e-10}))
        psi.canonical_form()
        empo=M.H_MPO.expectation_value(psi)
        eterm=term_energy(M,psi,a.L,a.U,a.w,a.g,alpha)
        E=empo+M.offset(a.L//2)
        assert abs(empo-eterm)<1e-7,(empo,eterm)
        nup=float(np.real(sum(psi.expectation_value_term([('Nu',i*2)],autoJW=True) for i in range(a.L))))
        ndn=float(np.real(sum(psi.expectation_value_term([('Nd',i*2)],autoJW=True) for i in range(a.L))))
        assert abs(nup-a.L/2)<1e-7 and abs(ndn-a.L/2)<1e-7,(nup,ndn)
        rec=dict(L=a.L,boundary='A',U=a.U,w=a.w,g=a.g,nmax=a.nmax,chi=chi,fraction=a.fraction,alpha=alpha,actual_chi=max(psi.chi),E_total=float(E),E_site=float(E/a.L),MPO=float(empo),term_sum=eterm,offset=M.offset(a.L//2),Nup=nup,Ndn=ndn,seconds=time.time()-t,stated_DMRG_E=float(res['E']),max_trunc_err=float(res.get('max_trunc_err',float('nan'))))
        records.append(rec);print(json.dumps(rec),flush=True);Path(a.out).write_text(json.dumps(records,indent=2))
if __name__=='__main__': main()
