"""Fresh guide test of R alone vs sign-changing GR and the parent. Terms use x/rs."""
from ablate import *
def verify(tag):
    h=inputs(tag);a=h.a;m=h.m;s=readout('ablate'+tag)
    def params(k):return variant(h,np.array(s[k]['node']),True)
    p=params('R');spec=[263000000+100*a.n,16,560,3500,6]
    check=bp.fdcheck(m,p,h.y[0,0,7:]);print(tag,check,flush=True)
    y=m.draw(p,*spec);w=1/(h.c+y[:,:,3]);w/=w.mean()
    np.save(cache/('newR'+tag),y);e=y[:,:,5]
    def jack(v):return err(leave(w*v)/leave(w))
    def half(t,d):return (t*d).mean(1)/t.mean(1)
    def z(v):return v.mean()/v.std(ddof=1)*np.sqrt(len(v))
    k=e.shape[1]//2;d=half(w,e)
    meta=dict(spec=spec,check=check,E=jack(e),balance=jack(y[:,:,2]-y[:,:,3]),ess=1/(w*w).mean(),
        groups=z(d[::2]-d[1::2]),time=z(half(w[:,:k],e[:,:k])-half(w[:,k:],e[:,k:])),p=p)
    print(tag,meta['E'],meta['groups'],meta['time'],flush=True)
    for key,Q in [('parent',h.fresh),('flip',params('flip'))]:
        meta[key]=measure(h,y,Q);print(tag,key,meta[key],flush=True)
        store('newR'+tag,meta)
if __name__=='__main__':
    for tag in sys.argv[1:]:verify(tag)
