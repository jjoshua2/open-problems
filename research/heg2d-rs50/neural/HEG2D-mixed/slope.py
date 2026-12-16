# SPDX-License-Identifier: Apache-2.0
"""Local log-density slopes at fixed fractional trial and fixed configurations."""
from data import *
from geometry import batch

def slope(k):
    n,r,_=dims(k)
    raw=np.load('draws/'+k+'.npz')['rows']
    flat=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([batch(k,flat[i:i+32],derivatives=True)
                 for i in range(0,len(flat),32)]).reshape(*raw.shape[:2],4,-1)[:,:,2:]
    R=[row(z[:,:,i]) for i in range(2)]
    v=raw[:,:,1]*1e6
    def calc(log_scale,moving):
        t=np.exp(log_scale)
        a=np.r_[spectral,0.,0.]
        if moving:
            a[0]=0
            a[4 if log_scale<0 else 5]=spectral[0]
        d=[]
        for j,(l,e,F,M,K) in enumerate(R):
            pot=v+z[:,:,j,2]
            d.append((l,(e-pot)/t**2+pot/t,F*np.sqrt(t),M/t**1.5,K/t))
        return corners(d,a=a)
    ys=[calc(0,False)]+[calc(s,m) for m in [False,True] for s in [-.001,.001]]
    for a,b in zip(ys[0],corners(fresh(k)[1][2:])):
        np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-7)
    def exponent(sl):
        i=np.array([contrasts([stats(y[sl]) for y in x])['interaction'][0] for x in ys])
        u,w=-np.diff(np.log(i[1:]).reshape(2,2),axis=1).ravel()/.002
        return np.array([u,w-u,w,4/3-w])
    p=exponent(slice(None))
    jack=np.array([exponent(np.arange(len(raw))!=j) for j in range(len(raw))])
    err=(len(raw)-1)*jack.std(axis=0,ddof=1)/np.sqrt(len(raw))
    print(k,p,err,flush=True)
    return dict(frozen_core=p[0],width=p[1],frozen_state=p[2],gap_to_four_thirds=p[3],jack_se=err)


if __name__=='__main__':
    save('slope.json',{k:slope(k) for k in targets})
