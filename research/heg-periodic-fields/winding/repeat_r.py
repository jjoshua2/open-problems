"""After the two-way bridge, an independent confirmation on 114 at the frozen R parameters."""
from ablate import *
tag='slopeS114';h=inputs(tag)
p=np.array(readout('newR'+tag)['p'])
spec=[264000000,12,528,3900,6]
y=h.m.draw(p,*spec);np.save(cache/'confirmR114',y)
w=1/(h.c+y[:,:,3]);e=y[:,:,5]
def jack(v):return err(leave(w*v)/leave(w))
def block(w,e):return (w*e).mean(1)/w.mean(1)
def z(x):return x.mean()/x.std(ddof=1)*np.sqrt(len(x))
k=e.shape[1]//2;d=block(w,e)
info=dict(spec=spec,E=jack(e),balance=jack(y[:,:,2]-y[:,:,3]),ess=w.mean()**2/(w*w).mean(),
        groups=z(d[::2]-d[1::2]),time=z(block(w[:,:k],e[:,:k])-block(w[:,k:],e[:,k:])))
print(info,flush=True)
v=measure(h,y,h.fresh);info['parent']=v
print(v,flush=True);store('confirmR114',info)
