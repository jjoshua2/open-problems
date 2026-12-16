# SPDX-License-Identifier: Apache-2.0
"""Size transfer of an extended SJB checkpoint with the exact two-dimensional cusp."""
from cases import key_for
import os,sys,json,time
from pathlib import Path
import numpy as np
label=sys.argv[1]
n,_,up,dn,rs=label.split('_')[:5]
N,NU,ND,RS=map(int,(n,up,dn,rs))
tag=Path('models')/label
tag.mkdir(exist_ok=True)
inst=tag/'geometry.json'
inst.write_text(json.dumps(dict(model='HEG2D',lattice='square',n_sites=N,boundary='P',instance_id='HEG2D/square_'+key_for(label),params=dict(rs=RS,N_up=NU,N_dn=ND,twist='Gamma')),indent=2))
os.environ['HEG_INSTANCE']=str(inst)
import sjb_vmc as vm
import heg2d_sjb as e
def initialize():
    source=('u' if ND else 'p')+str(RS)
    near=label.endswith('_near')
    raw=np.load('models/74_P_37_37_30/params.npz' if near else 'seeds/'+source+'.npz')
    n0={'p75':37,'u30':42,'u50':58}[source]
    if near:
        assert label in ('90_P_45_45_30_near','114_P_57_57_30_near')
        n0=74
    if label.endswith('_close'):
        assert label=='114_P_57_57_50_close'
        raw=np.load('seeds/bal74.npz')
        n0=74
    rs0=RS
    if label.endswith('_density'):
        assert label=='114_P_57_57_50_density'
        raw=np.load('models/74_P_37_37_30/params.npz')
        n0,rs0=74,30
    L0=rs0*np.sqrt(np.pi*n0)
    if 'uc' in raw:
        u,c,p=[raw[k] for k in ('uc','ec','p')]
    else:
        old=e.L
        e.L=L0
        u,c,p=e.from_patunz(raw)
        e.L=old
    u*=np.sqrt(RS/rs0)
    p*=np.sqrt(RS/rs0)
    # Express the donor radial fit at fixed r/rs. Re-expand on the new box.
    z=np.linspace(0,1,1601)
    v=z*np.sqrt(N/n0)
    def poly(a,t):return np.minimum(t-1,0.)**3*np.polynomial.polynomial.polyval(t,a)
    w=np.sqrt(.001+z)
    def fit(target,base,delta):
        a=np.array([poly(row,z) for row in delta]).T
        y=target-poly(base,z)
        return base+np.linalg.lstsq(a*w[:,None],y*w,rcond=None)[0]@delta
    for i,gm in enumerate([1/3,1.]):
        base=np.zeros(9);base[1]=-gm*e.L/2.
        u[i]=fit(poly(u[i],v),base,vm.UB)
        c[i]=fit(poly(c[i],v),np.zeros(8),vm.EB)
    p[:16]*=(n0/N)**.25
    p[16]*=N/n0
    if label.endswith("_close"):p[16]=0.
    e.check_cusp(u)
    return u,c,p
def export(u,c,p,name):
    a=e.L/2
    ca=u/a**(np.arange(9)+3)
    ce=c/a**(np.arange(8)+3)
    z=dict(u_par=np.delete(ca[0],1),u_anti=np.delete(ca[1],1),eta_par=ce[0],eta_anti=ce[1],p=p[:8],ps=p[8:16],w=np.array([p[16]/e.L**2]))
    for x,y in zip(e.from_patunz(z),(u,c,p)):np.testing.assert_allclose(x,y,rtol=1.e-9,atol=1.e-9)
    np.savez(tag/name,**z)
def main():
    start=time.time()
    u,c,p=initialize()
    export(u,c,p,'initial.npz')
    seed=730000+100*N+RS
    rng=np.random.default_rng(seed)
    ends=rng.random((16,N,2))
    h=.009*26/N*(50/RS)**.25
    hist=[]
    avg=[]
    for i in range(16):
        seeds=rng.integers(1,2**31-1,len(ends))
        E,T,K,O,acc,ends,moves=vm.sample(seeds,ends,u,c,p,1200 if i==0 else 120,96 if i<10 else 160,10,h,True)
        h=float(moves.mean())
        if i>=10:avg.append(np.r_[u.ravel(),c.ravel(),p])
        d,size=vm.direction(E,O,.025 if i<10 else .008,.14 if i<10 else .07,50. if i<10 else 80.)
        hist.append(dict(iteration=i,energy=float(E.mean()),sd=float(E.std()),acc=float(acc.mean()),step=h,size=size))
        print(label,i,round(E.mean()*1.e6,3),round(E.std()*1.e6,1),round(h,5),round(time.time()-start,1),flush=True)
        u+=d[:16].reshape(2,8)@vm.UB
        c+=d[16:32].reshape(2,8)@vm.EB
        p+=d[32:]
    a=np.mean(avg,axis=0)
    u,c,p=a[:18].reshape(2,9),a[18:34].reshape(2,8),a[34:]
    e.check_cusp(u)
    (tag/'train.json').write_text(json.dumps(hist,indent=2))
    export(u,c,p,'params.npz')
if __name__=='__main__':main()
