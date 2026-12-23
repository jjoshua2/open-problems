import sys,h5py,json
sys.path.insert(0,'/home/claude/quantum-many-body-leaderboard/verifier')
from qrec_verify import mps as M
import inspect
inst=json.load(open(sys.argv[1])); lx=int(inst['n_sites']**.5); N=lx*lx
o=[(k//lx)*lx+(k%lx if (k//lx)%2==0 else lx-1-k%lx) for k in range(N)]
m=M.build_mpo(inst,o); D=m.bond_dims() if callable(m.bond_dims) else m.bond_dims
for chi in map(int,sys.argv[2:]):
    b=[min(chi,2**min(k,N-k,20)) for k in range(N+1)]
    print(inst['instance_id'],chi,max(D),{k:(round(v,1) if not isinstance(v,str) else v) for k,v in M.cost_estimate(b,D,2).items()})
