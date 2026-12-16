# SPDX-License-Identifier: Apache-2.0
"""Audit the factor two in the registered Fourier completion with same-draw controls."""
import size_eval as ev, size_rule as sr, carrier
from base import *
from state_capped import _g_shells

tests={'draws':sr.cells[0],'common':sr.cells[1],'half':sr.cells[0],
       'long40':'37_P_37_0_40','long29':'29_P_29_0_30'}
def case(folder):
    k=tests[folder]
    source=sr.cells[0 if folder=='draws' else 1]
    fn={'draws':Path('models',k,'params.npz'),'half':Path('half',k+'_model.npz'),
        'common':Path('common',k+'_model.npz')}.get(folder,Path(folder,'parameters.npz'))
    n,r,up,L=box(k)
    m=box(sr.source(source))[0]
    modes=np.pad(sr.load_source(source)['p'],(0,4))*m
    p0=np.load(fn)['p']
    # Linear implementation, separate the mode-only and radial terms.
    fit=sr.rpa_charge(k[:-2]+'30')*np.interp(sr.wave(n),sr.wave(m),modes/sr.rpa_charge(sr.source(source)))
    pure=fit/n*np.sqrt(r/30)
    cand={'locked':p0,'normalized':.5*(p0+pure),'modes_only':pure}
    # Direct full G orbit vs half-orbit identity.
    x=np.load(Path(folder,k+'.npz'))['rows'][:2,0,2:2+2*n].reshape(2,n,2)
    gs=_g_shells(1.,8)
    half=[g[(g[:,0]>0)|((g[:,0]==0)&(g[:,1]>0))] for g in gs]
    y=modes0(x,gs,p0)
    np.testing.assert_allclose(y,2*modes0(x,half,p0),atol=1e-11)
    # Check actual Fourier matching at the working density before Jacobi rescaling.
    if r==30:
        p=dict(np.load(fn))
        H=p['cutoff']
        t,w=sr.leggauss(128)
        R=H*(1+t)/2
        def channel(a,g):
            return (R-H)**3*np.polynomial.polynomial.polyval(R,np.insert(a,1,(3*H*H*a[0]-g)/H**3))
        u=channel(p['u_par'],1/3)
        if up<n:u=(u+channel(p['u_anti'],1.))/2
        B=H/r**2*(sr.j0(np.outer(sr.wave(n),R/r))@(w*R*u))
        B0=sr.hankel(source,sr.wave(m))
        match=sr.rpa_charge(k)*np.interp(sr.wave(n),sr.wave(m),(modes+B0)/sr.rpa_charge(sr.source(source)))
        np.testing.assert_allclose(B+n*cand['normalized'],match,atol=1e-9,rtol=0)
    return k,fn,cand

def modes0(x,gs,p):
    return modes(x,np.vstack(gs),np.repeat(p,[len(g) for g in gs]))[0]

def report(folder,generate=False):
    k,fn,cand=case(folder)
    path=Path('convention',folder+'.npz')
    if generate:
        path.parent.mkdir(exist_ok=True)
        a=np.load(Path(folder,k+'.npz'))['rows']
        x=a.reshape(-1,a.shape[-1])
        orig=carrier.deltas
        try:
            carrier.deltas=ev.delta_fn(cand,cand['locked'])
            v=np.vstack([carrier.batch2(k,x[i:i+32]) for i in range(0,len(x),32)])
        finally:carrier.deltas=orig
        np.savez_compressed(path,z=v.reshape(24,80,3,len(cand),2))
    z=np.load(path)['z']
    d=ev.control_stats(k,z,cand,folder)
    for i,key in enumerate(cand):
        if not i:continue
        for j,arm in enumerate(['base','rec','rec_fix']):
            v=d[key][arm]
            splits=v['splits']
            v['split_z']=[abs(a[0]-b[0])/np.hypot(a[1],b[1]) for a,b in zip(splits[::2],splits[1::2])]
            v['pass_gain']=bool(v['ok'] and max(v['split_z'])<=3 and v['rhat']<=1.05)
    return d

def check(folder):
    import pressure
    from size_checks import build_base
    k,fn,cand=case(folder)
    pressure.params=lambda name:dict(np.load(fn))
    pressure.raw_data=lambda name:np.load(Path(folder,k+'.npz'))
    pressure.new=[]
    pressure.build=build_base
    return pressure.test_pressure(k,ev.delta_fn(cand,cand['locked']))

if __name__=='__main__':
    save('convention.json',{f:report(f,True) for f in tests})
    save('orbit_checks.json',{f:dict(stress=check(f)) for f in tests})
