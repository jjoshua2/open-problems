# SPDX-License-Identifier: Apache-2.0
"""Smooth Coulomb amplitude changes only. The physical Hamiltonian is unchanged."""
from base import *
from scipy.special import erfc
from audit import diag
from size_eval import delta_fn
import sys
from functools import lru_cache
dev={'26':('../HEG2D-tangent/repeat','26_P_13_13_30'),'21':('../HEG2D-tangent/repeat','21_P_21_0_30'),
     '37x':('long40','37_P_37_0_40'),'42x':('charge','42_P_21_21_20')}
new={'18':('breadth','18_P_9_9_30'),'58':('breadth','58_P_29_29_30'),
     '29':('long29','29_P_29_0_30'),'37':('half','37_P_37_0_30'),'42':('common','42_P_21_21_30'),
     '29s':('future','29_P_29_0_20'),'29x':('future','29_P_29_0_40'),'37s':('half','37_P_37_0_20')}
cases={**dev,**new}

@lru_cache(None)
def kernels(k):
    n,r,up,L=box(k)
    t=tau50*(r/50)**1.5
    p=reciprocal(r)[0]
    # Half orbit, coefficient for |rho|^2-N. q=k*rs, a=2 sqrt(tau) k.
    h=int(np.ceil(8*L/(4*np.pi*np.sqrt(t))))
    v=np.array([(i,j) for i in range(h+1) for j in range(-h,h+1) if i or j>0])
    g=2*np.pi*np.linalg.norm(v,axis=1)/L
    cut=2*np.sqrt(t)*g<=8
    v,g=v[cut],g[cut]
    q=g*r
    a=2*np.sqrt(t)*g
    core=erfc(a)
    hole=np.exp(-q*q/4)
    d={'reference':0*core,'wide':erfc(np.sqrt(p)*a)-core,
       'narrow':erfc(a/np.sqrt(p))-core,'heat':np.exp(-a*a)-core,
       'heat_time':np.exp(-p*a*a)-core,'screen':-hole*core,
       'double':(hole-2)*hole*core,'heat_screen':(1-hole)*np.exp(-a*a)-core,
       'long':hole*core,'bare_heat':np.exp(-a*a)/p-core}
    pref=-p*t*2*np.pi/(L**2*g)
    return 2*np.pi*v,np.column_stack(list(d.values()))*pref[:,None],list(d)

def delta(x,k):
    v,p,names=kernels(k)
    m,n,_=x.shape
    phase=x@v.T
    c,s=np.cos(phase),np.sin(phase)
    C,S=c.sum(1),s.sum(1)
    f=(C*C+S*S-n)@p
    g=(2*(c*S[:,None]-s*C[:,None]))@(v[:,:,None]*p[:,None,:]).reshape(len(v),-1)
    return f,g.reshape(m,2*n,-1)

def transform(k,raw,ref,fn=delta):
    n,r,up,L=box(k)
    s=1e6/(2*n*L**2)
    x,u=positions(raw,n)
    f,g=fn(x,k)
    D,H=fields(x,np.zeros_like(u),n/26)[2:4]
    t=tau50*(r/50)**1.5
    p,q=reciprocal(r)[:2]
    C,Q=gauss(x,L,up,r/4)
    grad=u-p*t*potential(x,L,t)[1][:,:,2]-q*L**2/t*mul(H,D)-Q
    R=np.concatenate([grad[:,:,None],g],axis=2)
    y=x.copy()
    for i in range(8):
        if i:D,H=fields(y,np.zeros_like(u),n/26)[2:4]
        J=np.eye(2*n)+H/8
        assert (np.linalg.slogdet(J)[0]>0).all()
        R=np.linalg.solve(J,R)
        y+=D.reshape(x.shape)/8
    w=R[:,:,0]+gauss(y,L,up,r/4)[1]
    U=R[:,:,1:]
    de=s*(np.sum(U*U,axis=1)+2*np.einsum('ij,ijk->ik',w,U)-2*np.einsum('ij,ijk->ik',u,g))
    return ref[:,None,:]+np.stack([2*f,de],axis=2)

def record(y,ref):
    d=diag([ref,y],{0:1,1:-1})
    e=diag([y],{0:1})
    m=stats(y)
    d.update(energy=e['value'],energy_rhat=e['rhat'],energy_split=e['split_z'],ess=m[3],peak=m[5])
    d['pass_stats']=bool(m[3]>=.15 and m[5]<=.25 and max(d['rhat'],e['rhat'])<=1.05 and max(d['split_z']+e['split_z'])<=3)
    return d

def compare(label,generate=False,fn=delta,names=None,dest='plasma'):
    folder,k=cases[label]
    if names is None:names=kernels(k)[2]
    root=Path(dest)
    root.mkdir(exist_ok=True)
    path=root/(label+'.npz')
    ref=np.load(Path(folder,k+'_arms.npz'))['z'][7]
    if generate:
        a=np.load(Path(folder,k+'.npz'))['rows']
        raw=a.reshape(-1,a.shape[-1])
        z=ref.reshape(-1,2)
        x=positions(raw[:5],box(k)[0])[0]
        dx=np.random.default_rng(711).normal(size=x.shape)/x.shape[1]
        h=1.e-5
        fd=(fn(x+h*dx,k)[0]-fn(x-h*dx,k)[0])/(2*h)
        np.testing.assert_allclose(fd,np.einsum('ij,ijk->ik',dx.reshape(5,-1),fn(x,k)[1]),atol=1.e-6,rtol=1.e-6)
        out=np.vstack([transform(k,raw[i:i+32],z[i:i+32],fn) for i in range(0,len(raw),32)])
        np.savez_compressed(path,z=out.reshape(24,80,len(names),2))
    a=np.load(path)['z']
    np.testing.assert_allclose(a[:,:,0],ref)
    report={name:record(a[:,:,i],ref) for i,name in enumerate(names) if i}
    print(label,[(j,*np.round(v['value'],2),round(float(v['ess']),2),v['pass_stats']) for j,v in report.items()],flush=True)
    return report
if __name__=='__main__':
    for name in sys.argv[1:]:
        save('plasma/'+name+'.json',compare(name,True))
