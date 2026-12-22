"""Longitudinal static spin contrast, identical physical q for both 128 twists. Crystals pinned."""
from three import *
def run(key):
    y=bank('race'+key);x=y[:,:,7:].reshape(*y.shape[:2],128,2)
    z=load(key);m=int(z['p'][99])
    spin=np.where(np.arange(128)<m,1.,-1.)
    q=2*np.pi*np.linalg.inv(fc.L.T)[1];M=np.pi*np.linalg.inv(fc.a.T)[0]
    assert np.allclose(fc.L@M/(2*np.pi),np.rint(fc.L@M/(2*np.pi)))
    out={}
    for k,u in [('low',q),('stripe',M)]:
        f=np.exp(1j*(x@u));h=abs(f@spin)**2/128**2
        out[k]=dict(spin=err(leave(h)),charge=err(leave(abs(f.sum(-1))**2/128**2)))
    print(key,np.round([*out['low']['spin'],*out['stripe']['spin']],7))
    return out
if __name__=='__main__':
    save('peaks',{name+str(j):run(name+str(j)) for name in ('LPM','LFM','Rstripe','LWCfm') for j in [0,1]})
