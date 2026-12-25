import sys,json,time; sys.path.insert(0,'/tmp/vblocks')
from qrec_verify import mps as M, mps_blocks as B
path,inst=sys.argv[1:3]; inst=json.load(open(inst)); m=M.load(path); mpo=M.build_mpo(inst,m.order)
p=B.Plan(m.tensor,m.n_sites,mpo.W,m.basis); e=B.contract(p)['value']; p2=B.Plan(m.tensor,m.n_sites,mpo.W,m.basis,2); c=p2.cost(); print('H2 cost',c,flush=True)
if c['gb']<13:
    r=B.contract(p2); print(json.dumps(dict(path=path,chi=m.chi_max,E=e,var=r['value']-e*e,wall=r['wall_s'])),flush=True)
