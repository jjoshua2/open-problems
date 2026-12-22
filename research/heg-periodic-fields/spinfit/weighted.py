"""Reverse IBP on the guide distribution."""
from run import *
def compare(tag):
    a=initcase('S114');row=get('verifyP30S114')['row']
    z=bank(tag);x=z[:,:,7:].reshape(-1,a.d*a.n)
    t=np.stack([row['t'],a.t]);off=np.array([row['offset'],a.offset])
    vals=[]
    for i in range(0,len(x),64):
        F=t@a.source(x[i:i+64]);v,d,_=gate2(F[:,:,0]+off,0)
        g=F[:,:,1:]*d[:,:,None]
        vals.append(np.c_[2*(v[:,1]-v[:,0]),5.e5/a.n/a.r**2*((g[:,0]-g[:,1])**2).sum(1)])
    e=z[:,:,5];l,r=np.concatenate(vals).reshape(*e.shape,2).transpose(2,0,1)
    w=1/(500+z[:,:,3]);u=w*np.exp(l)
    diff=leave(u*(e+r))/leave(u)-leave(w*e)/leave(w)
    out=dict(gain=err(diff),ess=u.mean()**2/np.mean(u*u),peak=u.max()/u.mean())
    print(tag,out,flush=True);put('weighted'+tag,out)
if __name__=='__main__':
    for tag in sys.argv[1:]:compare(tag)
