"""Signed midpoint/endpoint bridge on both BCC54 crystals."""
from bridge_wc import *
from itertools import product
import bcc
def stat(v):return err(leave(v))
src=Path('lattice/translate.py').read_text()
exec(src[src.index('def proj('):src.index('def main(')].replace('    inv=np.linalg.inv(L)', '''    if key=='bcc54':L=.5*np.array([[-1,1,1],[1,-1,1],[1,1,-1]])@L
    inv=np.linalg.inv(L)''').replace('    return dict(seed=seed',"""    np.savez(cache/('weight'+key+'.npz'),a=W.reshape(h),b=(W*(e-v)).reshape(h))
    return dict(seed=seed"""))
if __name__=='__main__':
    for key in (sys.argv[1:] or ['bcc54','fX90']):
        if key=='bcc54':
            m,_=bcc.model();p=np.array(readout(key)['history'][-1]['p'])
        else:
            m=Parent('X90');p=m.alt
        m.activate(p);y=bank(key)
        print(key,y.shape,p[0],flush=True)
        z=proj(m.s,p,y,262004301+int(key=='bcc54'));store('move'+key,z);print(z,flush=True)
