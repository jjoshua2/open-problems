"""Kinetic identity and log-gradient tail diagnostic with exact guide weights."""
from run import *
def check(tag):
    y=bank(tag);T=y[:,:,3];D=y[:,:,2]-T
    w=1/(500+T) if tag.startswith('guide') else np.ones_like(D)
    z=leave(w);out=dict(peak=T.max(),energy=err(leave(w*y[:,:,5])/z),balance=err(leave(w*D)/z))
    for b in [5000,8000,10000,20000,100000]:
        h=T>b;wk=w*(1-h)
        out[str(b)]=dict(count=h.sum(),prob=err(leave(w*h)/z),tail=err(leave(w*h*D)/z),
            truncated=err(leave(wk*D)/leave(wk)))
    print(tag,out['10000'],flush=True)
    return out
if __name__=='__main__':
    put('nodecheck',{tag:check(tag) for tag in sys.argv[1:]})
