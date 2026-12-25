import sys,json,numpy as np; sys.path.insert(0,'/tmp/vblocks/tests')
from test_mps import tenpy_dmrg,fake_inst,row_order,snake_order,OUT,MPS
from adapters.mps_tenpy import write_tenpy
from qrec_verify import mps_blocks as B
from tenpy.algorithms import dmrg as _d
_run=_d.run
def run(psi,model,o): o=dict(o,max_trunc_err=None,chi_list={0:o['trunc_params']['chi_max']},norm_tol=None if False else 1e-5,max_sweeps=40); return _run(psi,model,o)
_d.run=run
S={'J1J2_4x5':(fake_inst('J1J2',4,5,'O',J2=.5),['up','down']*10,[8,12,18,27,40,60,90,1100]),
   'Heis_4x4P':(fake_inst('Heisenberg',4,4,'PP'),['up','down']*8,[10,15,22,33,50,75,300]),
   'J1J2_6x5':(fake_inst('J1J2',5,6,'O',J2=.5),['up','down']*15,[12,18,27,40,60,90,135,200,1500]),
   'Hub_3x4':(fake_inst('Hubbard',3,4,'O',Nf=5,U=8,t2=0.),['up','down']*5+['empty']*2,[20,30,45,70,105,160,240,2000])}
for name in sys.argv[1:]:
    inst,init,chis=S[name]; n=inst['n_sites']; order=np.arange(n); mpo=MPS.build_mpo(inst,order)
    for c in chis:
        psi,E,w,cm=tenpy_dmrg(inst,order,init,c); f=f'/tmp/mv/tp_{name}.h5'; write_tenpy(f,psi,order,energy=E,instance_id=inst['instance_id']); m=MPS.load(f)
        e=B.contract(B.Plan(m.tensor,n,mpo.W,m.basis))['value']; v=float('nan') if c>=1000 else B.contract(B.Plan(m.tensor,n,mpo.W,m.basis,2))['value']-e*e
        print(json.dumps(dict(path=name,chi=cm,E=e,var=v,dmrg=float(E),wall=w)),flush=True)
