"""Contract an exported frozen donor pair, optionally after energy-blind truncation."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from spin_check import evaluate
from transfer import predict


def verify(name,path,dim=0):
    source = json.loads(Path('raw',name+'.json').read_text())
    key = source['job']
    coupling = int(key[-1])/10
    w = predict(source,coupling)['weight']
    if dim:
        # Quantize only the saved tensors. Recompute the expectation in float64.
        out = Path(f'{name}-D{dim}.npz')
        subprocess.run([sys.executable,'compact.py',path,str(dim),out],check=True)
        with np.load(out,allow_pickle=False) as x:
            idx,val = x['idx'],x['val']
        np.savez_compressed(out,idx=idx,val=val.astype(np.float32))
        path = out
    result = evaluate(path,coupling,w)
    result.update(run=name,cap=dim or source['D'],source_energy=predict(source,coupling)['adaptive'],
                  sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())
    filename = Path('raw',Path(path).stem+'-check.json')
    filename.write_text(json.dumps(result,allow_nan=False)+'\n')
    print(filename,result['energy'],result['source_energy'],result['cpu'],flush=True)
    if not dim:
        assert abs(result['energy']-result['source_energy'])<1.e-10
        for k,ij in [('ll',(0,0)),('rr',(1,1)),('lr',(0,1))]:
            norm,j1,j2 = result[k]
            assert abs(norm-np.array(source['S'])[ij])<1.e-10
            for side,mat in [('left','L'),('right','R')]:
                assert abs(j1+source[side]*j2-np.array(source[mat])[ij])<1.e-10
        if source['D']==256:
            first=json.loads(Path('raw',key+'small.json').read_text())
            assert all(first[k]==source[k] for k in ('archive','L','R','S','probe_matrix'))


if __name__=='__main__':
    verify(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 0)
