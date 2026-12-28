"""Compare the sampler's reported energies with a second calculation."""
import ctypes as ct
import json
from pathlib import Path
import sys
import numpy as np
from run import pair, cells, here


def inspect(path):
    z=np.load(path)
    info=json.loads(str(z['info']))
    state=np.load(info['state'])
    n=196
    _,_,b,j=cells.cell(str(state['name']))
    c=pair.Cell(n,b,j,state['f'])
    samples=z['o'].reshape(-1,5)
    energy=samples[:,4]/n
    ids=np.unique([0, len(energy)//2, np.argmax(abs(energy-np.median(energy))),
                   np.argmin(energy),np.argmax(energy),np.argmax(samples[:,1]),
                   np.argmin(abs(samples[:,3]))])
    xs=np.ascontiguousarray(z['xs'].reshape(-1,n)[ids],np.int32)
    i,ip,dp,d=ct.c_int,pair.ip,pair.dp,ct.c_double
    fn=ct.CDLL(str(here/'audit.so')).audit
    fn.argtypes=[i,i,ip,ip,dp,dp,dp,d,d,i,ip,dp]
    fn.restype=None
    o=np.empty((len(ids),4))
    assert info['scale']>0
    fn(n,len(b),c.bi,c.bj,c.J,c.f,state['tw'],info['scale'],info['quadratic'],len(ids),xs,o)
    assert np.isfinite(o).all()
    return [dict(chain=int(k//info['steps']),draw=int(k%info['steps']+1),
                 recorded=float(energy[k]),rebuilt=r[2],difference=r[2]-energy[k],
                 host_difference=r[0]-samples[k,0]/n,
                 factor_difference=r[1]-samples[k,3],max_scaled_ratio_error=r[3])
            for k,r in zip(ids,o)]


if __name__=='__main__':
    print(json.dumps({Path(path).name:inspect(path) for path in sys.argv[1:]},allow_nan=False,indent=2))
