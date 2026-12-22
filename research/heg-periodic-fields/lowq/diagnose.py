"""Variance of a self-normalized ratio for iid draws, and separate chain-level mixing proxies."""
from kernels import *
def diagnose(tag):
    y=bank(tag);T=y[:,:,3];e=y[:,:,5];sign=y[:,:,1]
    c=500 if tag.startswith('guide') else read(tag)['c'] if tag.startswith(('pilot','matched','alt','mix')) else None
    w=1/(c+T) if c else np.ones_like(e);w/=w.mean()
    mu=(w*T).mean()
    out=dict(c=c,mu=mu,acceptance=y[:,-1,6].mean(),flipRate=np.mean(sign[:,1:]!=sign[:,:-1]),samples=y.shape[:2])
    for k,v in [('energy',e),('balance',y[:,:,2]-T)]:
        u=v-(w*v).mean();A=w*u
        d=dict(value=err(leave(w*v)/leave(w)),varianceRatio=A.shape[1]*np.var(A.mean(1),ddof=1)/np.var(A))
        if c:
            d['iidSD']={str(i):np.sqrt((i+mu)*(w*u*u/(i+T)).mean()) for i in [0.,.1*mu,.2*mu,.5*mu,mu,2*mu,500.]}
        out[k]=d
    print(tag,*np.round([out['flipRate'],out['energy']['varianceRatio'],*out['energy'].get('iidSD',{}).values()],3),flush=True)
    return out
if __name__=='__main__':
    write('diagnose',{k:diagnose(k) for k in ['profileB90','pilotB90','altB90','matchedB90','P30S74','pilotS74','P30S114','repeatS114','guideS114','guide2S114','mixS74','mixS114','mixB90']})
