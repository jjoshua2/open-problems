import numpy as np,ctypes as ct
import json
from pathlib import Path
import cells,pair

def main():
    old=Path('../acceptance')
    state=np.load("inputs/196-two_0.6_bc11.npz")
    _,_,b,j=cells.cell(str(state['name']))
    c=pair.Cell(196,b,j,state['f'])
    fn=ct.CDLL('./mix.so').controls
    fn.argtypes=[pair.ip,pair.ip,pair.dp,pair.dp,pair.dp,ct.c_int,pair.ip,pair.dp]
    fn.restype=None
    reference=json.loads((old/'condition.json').read_text())
    x=np.array([np.load(old/path)['xs'].reshape(-1,196)[v['index']] for path,v in reference.items()],dtype=np.int32)
    y=np.zeros((len(x),5))
    fn(c.bi,c.bj,c.J,c.f,state["tw"],len(x),x,y)
    exact=np.array([np.mean(r['interpolated']) for r in reference.values()])
    print(json.dumps(dict(inputs=list(reference),truth=exact.tolist(),energy=y[:,2].tolist(),
        max_error=abs(exact-y[:,2]).max(),shift_counts=y[:,3].tolist()),indent=2))
    np.savez_compressed('entry/nodes.npz',x=x,logpsi=y[:,0]+1j*np.pi*(y[:,1]<0))
    assert np.max(abs(exact-y[:,2]))<1.e-8 and np.all(y[:,3]>=1)
if __name__=='__main__':
    main()
