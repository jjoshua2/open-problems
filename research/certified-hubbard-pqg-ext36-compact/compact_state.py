"""Compress both approximate ADMM primal and dual states; no exact claim from compression."""
from pathlib import Path
import json,numpy as np
import warm_solve as w
from compress_ext36 import pack
P=Path(__file__).parent;R,S=w.basis(8,'ext36')
state=np.load(P/'final_state.npz');rho=float(state['rho'])
fz=[state[f'FZ{i}'] for i in range(len(S.lgroups))];fy=[state[f'FY{i}'] for i in range(len(S.lgroups))]
primal=dict(X=state['Z'],mu=np.zeros(1017),**{f'F{i}':x for i,x in enumerate(S.expand(fz))})
dual=dict(X=-rho*state['Y'],mu=np.zeros(1017),**{f'F{i}':-rho*x for i,x in enumerate(S.expand(fy))})
out={}
for label,d,bits in [('primal',primal,[(6,6,6),(8,8,8),(10,10,10),(12,12,12)]),('dual',dual,[(18,18,20),(20,20,22),(22,22,24),(24,24,26),(26,26,28)])]:
 for spec in bits:
  res,meta,enc=pack(*spec,w=d);tag=f'{label}{spec[0]}';np.savez_compressed(P/f'{tag}.npz',**res);(P/f'{tag}.json').write_text(json.dumps(dict(meta=meta,payload=enc,rho=rho)))
  out[tag]=len(enc);print('state',tag,len(enc),flush=True)
print('sizes',out,flush=True)
