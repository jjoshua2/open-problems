import sys; sys.path.insert(0,'/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify import continuum as cn
import numpy as np
for rs in [10,30,50,70,90]:
    c = cn.make_cell(3,'bcc',27,0,rs)
    ku,kd,op = cn.occupied_k(c)
    hf = cn.hf_energy(c)
    ew = cn.Ewald.build(c.A)
    print(rs, 'A=',np.round(c.A,4).tolist(), 'V',c.volume, 'openshell',op, 'nk',len(ku), 'hf',hf.get('energy') if isinstance(hf,dict) else hf, 'xi',ew.xi, 'nG',len(ew.G), 'kappa',ew.kappa)
    k2 = np.round((ku**2).sum(1),6); print('  k2 sorted', sorted(set(k2)), np.bincount(np.searchsorted(sorted(set(k2)),k2)))
